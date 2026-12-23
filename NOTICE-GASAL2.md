# NOTICE — GASAL2 attribution and license

This repository's work uses GASAL2-HIP pairwise extension in the in-house aligner.

- **Component:** GASAL2 (GPU accelerated sequence alignment library)
- **Upstream project:** https://github.com/nahmedraja/GASAL2
- **Paper:** Ahmed, N., Lévy, J., Ren, S., Mushtaq, H., Bertels, K. & Al-Ars, Z. GASAL2: a GPU accelerated sequence alignment library for high-throughput NGS data. *BMC Bioinformatics* **20**, 520 (2019). doi:10.1186/s12859-019-3086-9. Correction: *BMC Bioinformatics* **20**, 597 (2019). doi:10.1186/s12859-019-3185-7.
- **License:** Apache License, Version 2.0. The official upstream repository and the Availability statement of the BMC Bioinformatics paper both state Apache-2.0. A copy of the license is available at https://www.apache.org/licenses/LICENSE-2.0 .
- **Copyright/attribution:** Copyright and attribution belong to the GASAL2 authors and the upstream repository; see the upstream LICENSE and NOTICE files.
- **Build used in this work:** a prebuilt GASAL2 library targeting gfx1150, used through a local HIP port and run with `HSA_OVERRIDE_GFX_VERSION=11.5.0`. The exact upstream version/commit of that prebuilt binary is **not recorded** (`commit not recorded`); the source acquisition path, build log, and upstream commit hash are also not recorded. The compiled GASAL2 kernel symbol is not recorded.
- **Modification note:** The GASAL2 pairwise extension was used through a local HIP port inside the in-house pipeline; the upstream CUDA build was not run as-is. No endorsement by the GASAL2 authors is implied.

This notice is provided for attribution and provenance. It does not change the license of this repository's own code (see `LICENSE`) or documents/figures (see `LICENSE-DOCS`).
