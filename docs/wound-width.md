# Published-image wound-width estimate

**Status:** an individual-image diagnostic, not a measured cohort mean and not a new preregistered held-out test.

## Source and condition

Nuccitelli et al. 2008, *Imaging the electric field associated with mouse and human skin wounds*, [PMC3086402](https://pmc.ncbi.nlm.nih.gov/articles/PMC3086402/), Figure 6C. The caption identifies C as the linear wound scanned in D–G; F–G are the scans after 1 mM amiloride. Thus C is directly relevant to one amiloride example, unlike the other wound photographs or the later 2011 study.

Figure source: `https://cdn.ncbi.nlm.nih.gov/pmc/blobs/1f68/3086402/7c4600e4e1bc/nihms-284140-f0006.jpg` (560 × 1049 px in the copy measured on 2026-11-30). The image was not added to the repository.

## Pixel measurement

- Figure 6C includes a **1 mm** scale bar. Thresholding its dark centre over rows 385–392 gives x = 48–133 inclusive: **86 px/mm** in the displayed image. Including antialiased outer pixels changes this by only about 1–2%.
- The straight central wound segment around x = 50–75 has an approximately **9 px** transverse purple gap. Plausible upper/lower epidermal edges give **7–11 px**, owing to blur and the irregular boundary.
- Central estimate: `9 / 86 × 1000 = 105 µm`.
- Edge-uncertainty range: `7–11 / 86 × 1000 = 81–128 µm`.

The working image estimate is therefore **about 105 µm, plausibly 80–130 µm**. This is the transverse epidermal gap, not the separately reported 1–3 mm wound length. The estimate is limited by JPEG resolution, biological irregularity, photographic perspective and the absence of the original acquisition image. It is not a precision measurement.

## Conditional model row

The preregistered width grid already contains **120 µm**, inside the image-uncertainty range and selected here only from the photograph, before looking for a closer field match. Its completed result is:

- signed BFI field 0–100 µm beyond the edge: **−52.16 → −1.55 mV/mm** under the dose-derived full amiloride block;
- reduction: **97.04%**;
- unblocked and blocked far-band fields, full scans and diagnostics: `packages/epithelium-solver/runs/skin-width-bfi/result.json`, key `w120`.

For this individual image condition, the full-block model still does not reproduce the cohort's 64% reduction or 177 mV/mm absolute field. This does **not** validate or refute a cohort-wide instrument-based H1: Figure 6C is one example, the 177 mV/mm and 64 ± 7% values describe different wound sets, the model remains at 2 s, and the image-derived width was read post hoc. It does show that the approximately 100–120 µm gap visible in the amiloride example does not by itself explain the discrepancy.

A valid prospective held-out comparison still needs the gap width measured for each experimental wound, with the same pre/post intervention field observable and timing recorded.
