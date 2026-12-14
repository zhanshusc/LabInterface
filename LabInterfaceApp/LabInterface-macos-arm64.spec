# -*- mode: python ; coding: utf-8 -*-

from pathlib import Path
from PyInstaller.utils.hooks import collect_data_files, collect_submodules
from PyInstaller.utils.hooks.tcl_tk import tcltk_info


project_root = Path(SPECPATH).resolve()
tk_framework_binaries = []
for name, library in (("Tcl", tcltk_info.tcl_shared_library),
                      ("Tk", tcltk_info.tk_shared_library)):
    if not library or not Path(library).is_file():
        raise SystemExit(f"Cannot bundle the Python installation's {name} framework: {library!r}")
    tk_framework_binaries.append((library, "."))

analysis = Analysis(
    [str(project_root / "lab_interface.py")],
    pathex=[str(project_root)],
    binaries=tk_framework_binaries,
    datas=[(str(project_root / "imports" / "plotly_web" / filename), "imports/plotly_web")
           for filename in ("figure.html", "figure.js")]
          + collect_data_files("plotly", includes=["package_data/plotly.min.js"]),
    hiddenimports=collect_submodules("tkwry"),
    hookspath=[],
    hooksconfig={"matplotlib": {"backends": "Agg"}},
    runtime_hooks=[],
    excludes=["matlab", "seaborn", "IPython", "notebook", "pytest", "PyQt5", "PyQt6", "PySide2", "PySide6"],
    noarchive=False,
    optimize=0,
)

python_archive = PYZ(analysis.pure)

executable = EXE(
    python_archive,
    analysis.scripts,
    [],
    exclude_binaries=True,
    name="LabInterface",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=True,
    argv_emulation=False,
    target_arch="arm64",
    codesign_identity=None,
    entitlements_file=None,
)

collected = COLLECT(
    executable,
    analysis.binaries,
    analysis.datas,
    strip=False,
    upx=False,
    name="LabInterface",
)

application = BUNDLE(
    collected,
    name="LabInterface.app",
    icon=None,
    bundle_identifier="com.zhanshusc.labinterface",
    version="1.0.0",
    info_plist={
        "NSPrincipalClass": "NSApplication",
        "NSHighResolutionCapable": True,
        "LSMinimumSystemVersion": "14.0",
    },
)
