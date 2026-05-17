# Local Dependencies

This directory is the extraction target for `coordmotion-deps-windows-x64.zip`.

Expected layout:

```text
local/
  vcpkg_installed/x64-windows/   # optional combined package prefix
  packages/
    embree3/install/
  src/alglib/
```

Keep large binaries and generated dependency builds out of git. Release them as a separate dependency zip.
