# No-three-in-line wavefront certificate

Companion material for Thomas Prellberg’s [*A discrete wavefront construction for the no-three-in-line problem*](https://arxiv.org/abs/2612.12629). Applying Theorem 2 to a fitted 40 × 40 density and a warped wavefront gives an asymptotic lower bound exceeding **1.56010135** for the number of points divided by the grid side.

[Download the proof, certificate and verifier](./wavefront_certificate.zip?raw=true)

Extract the archive and open `ntil-wavefront/README.md`. The mathematical proof and tables are in `manuscript/Sweep.pdf`. The `baseline/` directory contains the integer inputs, C++17 verifier and the complete per-cell output. Replaying the certificate requires Python 3.8 or later and GCC or Clang with signed 128-bit integer support.

The archive also contains the stricter checker and pilot data for **1.5640**. Full verification at this threshold is outstanding. The included complete certificate establishes the 1.56010135 bound.

SHA-256 of the ZIP file: `b2d16d3d25a6a4d376b8e92cda49d86b9861d67454793069698a1e50984bad30`
