# Local Dependencies

This directory is the extraction target for `coordmotion-deps-windows-x64.zip`.

Expected layout:

```text
local/
  vcpkg_installed/x64-windows/   # optional combined package prefix
  packages/
    embree3/install/
    cgal/
    tbb/
    gmp/
    mpfr/
    clp/
  runtime/windows/bin/
  src/alglib/
```

`src/alglib` contains ALGLIB for the default Windows build. ALGLIB is a third-party dependency and is licensed under its own license.

Source dependencies such as `pugixml`, `quickhull`, `clipper`, and libigl's `external` dependencies are not part of this zip layout. They are expected to live in `SourceCode/OpenSource/ext` and are built from that local source tree.

Keep large binaries and generated dependency builds out of git. Release them as a separate dependency zip.
