# Third-Party Notices for kp-mmseqs2 (HarrierCluster)

`kp-mmseqs2` (`0.1.0rc1`, suite `Kairyu-Prot`, internal codename `HarrierCluster`) is a Kairyu Apple Silicon ARM64 NEON, Linux ARM64, and RAM-budget packaging of upstream `soedinglab/MMseqs2` (`20-ae60e`, commit `ae60ef6964f3de689139bcfe290d9fad18f70b06`).

## Upstream and Bundled Components

1. **MMseqs2 (`20-ae60e`)**
   - Upstream repository: `https://github.com/soedinglab/MMseqs2`
   - Pinned release tag / commit: `20-ae60e` (`ae60ef6964f3de689139bcfe290d9fad18f70b06`)
   - License: MIT License (see `LICENSE.md`)
   - Copyright: `Copyright (c) 2024 The MMseqs2 Development Team` (Martin Steinegger, Milot Mirdita, Johannes Soeding, et al.)

2. **Vendored C/C++/Rust Libraries in `lib/`**
   - `lib/alp`: Public Domain (NCBI ALP E-value estimation library)
   - `lib/base64`: BSD-2-Clause
   - `lib/block-aligner`: MIT License (SIMD banded alignment in Rust, compiled offline via `lib/corrosion`)
   - `lib/corrosion`: MIT License (CMake Rust integration)
   - `lib/fast_float`: Apache-2.0 / MIT / BSL-1.0
   - `lib/fmt`: MIT License
   - `lib/ips4o`: BSD-2-Clause (In-place Parallel Super Scalar Samplesort)
   - `lib/ksw2`: MIT License (Heng Li)
   - `lib/libmarv`: MIT License
   - `lib/microtar`: MIT License
   - `lib/nedmalloc`: BSL-1.0 (used only on Cygwin)
   - `lib/simde`: MIT License (SIMD Everywhere)
   - `lib/tantan`: MPL-2.0 (`Author: Martin C. Frith 2010`, `SPDX-License-Identifier: MPL-2.0`)
   - `lib/tinyexpr`: Zlib License
   - `lib/xxhash`: BSD-2-Clause
   - `lib/zstd`: BSD-3-Clause / GPL-2.0 dual license (used under BSD-3-Clause)

3. **Dynamic Runtime Libraries**
   - `zlib` (`-lz`, zlib License), `libbz2` (`-lbz2`, BSD-style License)
   - OpenMP runtime: `libomp` on macOS Apple Clang (Apache-2.0 with LLVM Exception) or `libgomp` on Linux GCC (GPL-3.0 with GCC Runtime Library Exception), optional via `-DREQUIRE_OPENMP=0`.
