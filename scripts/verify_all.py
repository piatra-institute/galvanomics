#!/usr/bin/env python3
"""One-command clean-checkout verification across all 6 Galvanomics packages,
paper vector figures, and the offline archival dashboard.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGES_DIR = ROOT / "packages"


@dataclass
class CheckResult:
    name: str
    passed: bool
    tests_passed: int
    elapsed_s: float
    detail: str


PACKAGES: list[tuple[str, list[str], bool]] = [
    ("tissue-bundle", ["-q"], False),
    ("epithelium-solver", ["-q"], False),
    ("betse-adapter", ["-q"], True),
    ("blender-addon", ["-m", "not blender", "-q"], False),
    ("bio-compiler", ["-q"], False),
    ("cellgemma-adapter", ["-q"], False),
]


def _run(cmd: list[str], *, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd,
        cwd=ROOT,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )


def _parse_passed(output: str) -> int:
    m = re.search(r"(\d+)\s+passed", output)
    return int(m.group(1)) if m else 0


def verify_package(pkg: str, pytest_args: list[str], isolate_home: bool) -> CheckResult:
    t0 = time.perf_counter()
    pkg_dir = PACKAGES_DIR / pkg
    env = os.environ.copy()
    tmp_home: tempfile.TemporaryDirectory[str] | None = None
    if isolate_home:
        tmp_home = tempfile.TemporaryDirectory(prefix="galvanomics_betse_home_")
        env["HOME"] = tmp_home.name
        # Preserve uv cache paths so isolated HOME does not trigger re-downloads.
        if "UV_CACHE_DIR" not in env:
            default_uv_cache = Path.home() / ".cache" / "uv"
            mac_uv_cache = Path.home() / "Library" / "Caches" / "uv"
            if mac_uv_cache.exists():
                env["UV_CACHE_DIR"] = str(mac_uv_cache)
            elif default_uv_cache.exists():
                env["UV_CACHE_DIR"] = str(default_uv_cache)

    try:
        lint = _run(["uv", "run", "--directory", str(pkg_dir), "ruff", "check", "."], env=env)
        if lint.returncode != 0:
            msg = (lint.stdout + "\n" + lint.stderr).strip()
            return CheckResult(pkg, False, 0, time.perf_counter() - t0, f"ruff failed:\n{msg}")

        test = _run(
            ["uv", "run", "--directory", str(pkg_dir), "pytest", *pytest_args],
            env=env,
        )
        elapsed = time.perf_counter() - t0
        if test.returncode != 0:
            msg = (test.stdout + "\n" + test.stderr).strip()
            return CheckResult(pkg, False, 0, elapsed, f"pytest failed:\n{msg}")

        n_pass = _parse_passed(test.stdout)
        return CheckResult(pkg, True, n_pass, elapsed, f"ruff ok · {n_pass} passed")
    finally:
        if tmp_home is not None:
            tmp_home.cleanup()


def verify_scripts_and_artifacts() -> list[CheckResult]:
    results: list[CheckResult] = []
    bio_dir = str(PACKAGES_DIR / "bio-compiler")

    # 1. Lint root scripts
    t0 = time.perf_counter()
    strict_scripts = [
        str(ROOT / "scripts" / "build_paper_figures.py"),
        str(ROOT / "scripts" / "verify_all.py"),
    ]
    preprint_script = ROOT / "scripts" / "build_preprint.py"
    if preprint_script.exists():
        strict_scripts.append(str(preprint_script))

    r1 = _run(["uv", "run", "--directory", bio_dir, "ruff", "check", *strict_scripts])
    r2 = _run(
        [
            "uv",
            "run",
            "--directory",
            bio_dir,
            "ruff",
            "check",
            "--ignore",
            "E501",
            str(ROOT / "scripts"),
        ]
    )
    ok_lint = r1.returncode == 0 and r2.returncode == 0
    detail_lint = "ruff ok" if ok_lint else (r1.stdout + r1.stderr + r2.stdout + r2.stderr).strip()
    results.append(CheckResult("scripts-lint", ok_lint, 0, time.perf_counter() - t0, detail_lint))

    # 2. Build & XML-validate vector paper figures
    t0 = time.perf_counter()
    fig_run = _run([sys.executable, str(ROOT / "scripts" / "build_paper_figures.py")])
    svg_files = sorted((ROOT / "docs" / "figures" / "paper").glob("*.svg"))
    if fig_run.returncode != 0 or not svg_files:
        results.append(
            CheckResult(
                "paper-figures",
                False,
                0,
                time.perf_counter() - t0,
                (fig_run.stdout + fig_run.stderr).strip(),
            )
        )
    else:
        xml_err = None
        for svg in svg_files:
            try:
                ET.parse(svg)
            except ET.ParseError as exc:
                xml_err = f"{svg.name}: {exc}"
                break
        results.append(
            CheckResult(
                "paper-figures",
                xml_err is None,
                0,
                time.perf_counter() - t0,
                f"{len(svg_files)} SVGs XML-valid" if xml_err is None else xml_err,
            )
        )

    # 3. Build dashboard & syntax-check embedded JS
    t0 = time.perf_counter()
    dash_run = _run([sys.executable, str(ROOT / "scripts" / "build_dashboard.py")])
    dash_path = ROOT / "docs" / "dashboard.html"
    if dash_run.returncode != 0 or not dash_path.exists():
        results.append(
            CheckResult(
                "dashboard-html",
                False,
                0,
                time.perf_counter() - t0,
                (dash_run.stdout + dash_run.stderr).strip(),
            )
        )
    else:
        html = dash_path.read_text(encoding="utf-8")
        m = re.search(r"<script>(.*)</script>", html, flags=re.S)
        node_bin = shutil.which("node")
        if m and node_bin:
            with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as tf:
                tf.write(m.group(1))
                js_tmp = Path(tf.name)
            try:
                nj = _run([node_bin, "--check", str(js_tmp)])
                ok_js = nj.returncode == 0
                js_note = "node --check ok" if ok_js else nj.stderr.strip()
            finally:
                js_tmp.unlink(missing_ok=True)
        else:
            ok_js = m is not None
            js_note = "script block present (node skipped)"
        results.append(
            CheckResult(
                "dashboard-html",
                ok_js,
                0,
                time.perf_counter() - t0,
                f"{dash_path.stat().st_size // 1024} KiB · {js_note}",
            )
        )

    # 4. Build preprint HTML/PDF & verify zero unrendered LaTeX macros
    t0 = time.perf_counter()
    prep_run = _run([sys.executable, str(ROOT / "scripts" / "build_preprint.py")])
    prep_html = ROOT / "docs" / "preprint-cornea.html"
    prep_pdf = ROOT / "docs" / "preprint-cornea.pdf"
    if prep_run.returncode != 0 or not prep_html.exists():
        results.append(
            CheckResult(
                "preprint-cornea",
                False,
                0,
                time.perf_counter() - t0,
                (prep_run.stdout + prep_run.stderr).strip(),
            )
        )
    else:
        leaks = re.findall(r"\\[a-zA-Z]+|\$\$", prep_html.read_text(encoding="utf-8"))
        pdf_note = (
            f"pdf {prep_pdf.stat().st_size // 1024} KiB"
            if prep_pdf.exists()
            else "html only (no Chrome)"
        )
        results.append(
            CheckResult(
                "preprint-cornea",
                len(leaks) == 0,
                0,
                time.perf_counter() - t0,
                f"0 LaTeX leaks · {pdf_note}" if not leaks else f"LaTeX leaks: {leaks}",
            )
        )

    return results


def main() -> int:
    t_start = time.perf_counter()
    all_results: list[CheckResult] = []

    print("Galvanomics Full Verification Suite")
    print("=" * 72)
    for pkg, args, isolate in PACKAGES:
        res = verify_package(pkg, args, isolate)
        all_results.append(res)
        mark = "PASS" if res.passed else "FAIL"
        print(f"[{mark}] {res.name:<20} {res.elapsed_s:>6.2f}s  {res.detail}")

    for res in verify_scripts_and_artifacts():
        all_results.append(res)
        mark = "PASS" if res.passed else "FAIL"
        print(f"[{mark}] {res.name:<20} {res.elapsed_s:>6.2f}s  {res.detail}")

    print("-" * 72)
    total_tests = sum(r.tests_passed for r in all_results)
    failed = [r for r in all_results if not r.passed]
    total_s = time.perf_counter() - t_start
    print(
        f"Summary: {len(all_results) - len(failed)}/{len(all_results)} checks passed · "
        f"{total_tests} automated tests passed · {total_s:.1f}s"
    )
    if failed:
        for f in failed:
            print(f"\n--- FAILURE: {f.name} ---\n{f.detail}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
