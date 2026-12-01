#!/usr/bin/env python3
"""Render 3D tissue and molecular nanoscope PNGs headlessly via Blender into docs/figures/."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ADDON = ROOT / "packages" / "blender-addon"
FIGURES = ROOT / "docs" / "figures"
DEFAULT_SKIN_BUNDLE = (
    ROOT
    / "packages"
    / "cellgemma-adapter"
    / "data"
    / "work"
    / "keratinocyte-bridge"
    / "bundles"
    / "baseline"
    / "baseline.tbundle"
)
FALLBACK_SKIN_BUNDLE = (
    ROOT / "packages" / "epithelium-solver" / "data" / "work" / "skin-forearm" / "skin-forearm.tbundle"
)

sys.path.insert(0, str(ADDON / "scripts"))
from blender_bin import blender_bin  # noqa: E402


def render_bundle(bundle_dir: Path, out_png: Path, frame: int | None = None) -> None:
    blender = blender_bin()
    if blender is None:
        raise RuntimeError("Blender binary not found; set BLENDER_BIN or install Blender.app")
    subprocess.run([sys.executable, str(ADDON / "scripts" / "build_extension.py")], check=True)
    (zip_path,) = (ADDON / "dist").glob("*.zip")
    FIGURES.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="galvanomics-blender-") as tmp:
        tmp_path = Path(tmp)
        env = {**os.environ, "BLENDER_USER_RESOURCES": str(tmp_path / "user")}
        subprocess.run(
            [
                blender,
                "--command",
                "extension",
                "install-file",
                "-r",
                "user_default",
                "-e",
                str(zip_path),
            ],
            check=True,
            env=env,
        )
        blend = tmp_path / "scene.blend"
        subprocess.run(
            [
                blender,
                "-b",
                "--factory-startup",
                "--python-exit-code",
                "1",
                "-P",
                str(ADDON / "scripts" / "make_demo.py"),
                "--",
                str(bundle_dir),
                str(blend),
            ],
            check=True,
            env=env,
        )
        render_py = tmp_path / "render_still.py"
        frame_expr = f"{frame}" if frame is not None else "scene.frame_end"
        render_py.write_text(
            "import bpy\n"
            "scene = bpy.context.scene\n"
            f"scene.frame_set({frame_expr})\n"
            "scene.render.resolution_x = 960\n"
            "scene.render.resolution_y = 600\n"
            "scene.render.image_settings.file_format = 'PNG'\n"
            f"scene.render.filepath = {str(out_png.resolve())!r}\n"
            "bpy.ops.render.render(write_still=True)\n",
            encoding="utf-8",
        )
        subprocess.run(
            [
                blender,
                "-b",
                "--python-exit-code",
                "1",
                str(blend),
                "-P",
                str(render_py),
            ],
            check=True,
            env=env,
        )


def render_nanoscope(bundle_dir: Path, out_png: Path) -> None:
    blender = blender_bin()
    if blender is None:
        raise RuntimeError("Blender binary not found")
    subprocess.run([sys.executable, str(ADDON / "scripts" / "build_extension.py")], check=True)
    (zip_path,) = (ADDON / "dist").glob("*.zip")
    with tempfile.TemporaryDirectory(prefix="galvanomics-nano-") as tmp:
        tmp_path = Path(tmp)
        env = {**os.environ, "BLENDER_USER_RESOURCES": str(tmp_path / "user")}
        subprocess.run(
            [
                blender,
                "--command",
                "extension",
                "install-file",
                "-r",
                "user_default",
                "-e",
                str(zip_path),
            ],
            check=True,
            env=env,
        )
        subprocess.run(
            [
                blender,
                "-b",
                "--factory-startup",
                "--python-exit-code",
                "1",
                "-P",
                str(ADDON / "scripts" / "smoke_nanoscope.py"),
                "--",
                str(bundle_dir),
                str(out_png.resolve()),
            ],
            check=True,
            env=env,
        )


def main() -> None:
    if len(sys.argv) >= 3:
        bundle = Path(sys.argv[1]).resolve()
        out_png = Path(sys.argv[2]).resolve()
        render_bundle(bundle, out_png)
        print(f"wrote {out_png}")
        return
    bundle = DEFAULT_SKIN_BUNDLE if DEFAULT_SKIN_BUNDLE.exists() else FALLBACK_SKIN_BUNDLE
    render_bundle(bundle, FIGURES / "skin-forearm-3d.png")
    print(f"wrote {FIGURES / 'skin-forearm-3d.png'}")
    render_nanoscope(bundle, FIGURES / "skin-nanoscope.png")
    print(f"wrote {FIGURES / 'skin-nanoscope.png'}")


if __name__ == "__main__":
    main()
