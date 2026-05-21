<h1 align="center">Computational Design of Coordinate-Motion Assemblies</h1>

<p align="center">
  <img src="resources/teaser.png" alt="Teaser" width="1060">
</p>

<p align="center">
  <strong>Yukun Lu</strong>
  ·
  <a href="https://kechern.github.io/"><strong>Ke Chen</strong></a>
  ·
  <a href="http://staff.ustc.edu.cn/~lgliu/"><strong>Ligang Liu</strong></a>
  ·
  <a href="https://songpenghit.github.io/"><strong>Peng Song</strong></a>
</p>

<p align="center">
  <a href="resources/Paper.pdf">
    <img src='https://img.shields.io/badge/Paper-PDF-red?style=flat-square' alt='Paper PDF' style="vertical-align: middle;">
  </a>
  <a href="https://sutd-cgl.github.io/supp/Publication/projects/2026-SIGGRAPH-CoordinateMotion/index.html" style="padding-left: 0.5rem;">
    <img src='https://img.shields.io/badge/Project-Page-blue?style=flat-square' alt='Project Page' style="vertical-align: middle;">
  </a>
</p>

This repository accompanies the SIGGRAPH 2026 paper [Computational Design of Coordinate-Motion Assemblies](https://sutd-cgl.github.io/supp/Publication/projects/2026-SIGGRAPH-CoordinateMotion/index.html). It provides the source code, build instructions, and dependency notes for reproducing and experimenting with the computational design pipeline introduced in the paper.

# How to build

This release is tested on **Windows x64** with **Visual Studio 2022** and **CMake**.

## 1. Install tools

Install:

- Visual Studio 2022 with **Desktop development with C++**
- Microsoft Visual C++ Redistributable 2015-2022 x64
- CMake

## 2. Prepare dependencies

Download `coordmotion-deps-windows-x64.zip` from the release page and extract it into the repository root. After extraction, the repository should contain:

```text
local/
  vcpkg_installed/x64-windows/   # optional combined package prefix
  packages/
    embree3/install/
  src/alglib/
```

## 3. Configure

Run from the repository root:

```powershell
cmake -S . -B build/win-release -G "Visual Studio 17 2022" -A x64 `
  -DCOORDMOTION_USE_LOCAL_DEPS=ON `
  -DCOORDMOTION_BUILD_GUI=ON
```

## 4. Build

```powershell
cmake --build build/win-release --config Release --target coordmotion_gui
```

## 5. Run

The executable is generated at:

```text
bin/Release/coordmotion_gui.exe
```

## License

The original source code authored by the project authors is licensed under the MIT License.
Third-party dependencies are licensed under their own licenses.

# How to use

Run the GUI after a successful build.

Please check the video below for a quick walkthrough of the basic workflow:

[![Basic usage walkthrough](resources/basic_usage_preview.jpg)](https://github.com/user-attachments/assets/f7915908-1c6d-4bcf-8417-532adf07db2a)

In the **Design** panel, the exposed decomposition parameters are:

- **Joint Length**: controls the target length/depth scale of the generated joint/contact feature. Pro Tip: default value 0.3 is suitable for 3-4 parts. For more part number, decrease the value to increase the chance of success geometry realization.
- **Num Contact**: controls how many key contact candidates are sampled for each contact pair during decomposition.
- **Num Seeds**: controls how many randomized search seeds are tried during decomposition; larger values can improve the chance of finding a valid result, but take longer.



# Citation
  ```
  @inproceedings {Lu-2026-Coordinate-MotionAssemblies,
    author   = {Yukun Lu and Ke Chen and Ligang Liu and Peng Song},
    title        = {Computational Design of Coordinate-Motion Assemblies},
    booktitle = {SIGGRAPH 2026 Conference Papers},
    year      = {2026}}
  ```

# Acknowledgements
We thank the reviewers for their valuable comments. This work was supported by the Singapore MOE AcRF Tier 2 Grants (MOE-T2EP20222-0008, MOE-T2EP20123-0016), Laoshan Laboratory (No. LSKJ202300305) and the National Natural Science Foundation of China (62025207).
