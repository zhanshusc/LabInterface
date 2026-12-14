#!/usr/bin/env bash

set -euo pipefail

app_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$app_root"

if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "This build must run on macOS." >&2
    exit 1
fi

if [[ "$(uname -m)" != "arm64" ]]; then
    echo "This build must run on an Apple Silicon runner, not $(uname -m)." >&2
    exit 1
fi

python_arch="$(python -c 'import platform; print(platform.machine())')"
if [[ "$python_arch" != "arm64" ]]; then
    echo "Python must be ARM64, not $python_arch." >&2
    exit 1
fi

python -m PyInstaller --clean --noconfirm LabInterface-macos-arm64.spec

app_bundle="$app_root/dist/LabInterface.app"
app_binary="$app_bundle/Contents/MacOS/LabInterface"
archive="$app_root/dist/LabInterface-macOS-arm64.zip"

if [[ ! -x "$app_binary" ]]; then
    echo "PyInstaller did not create the expected application binary." >&2
    exit 1
fi

binary_archs="$(lipo -archs "$app_binary")"
if [[ "$binary_archs" != "arm64" ]]; then
    echo "Expected an ARM64 binary, but found: $binary_archs" >&2
    exit 1
fi

# Check native and local web assets before trying to start the bundle.
export LABINTERFACE_APP_BUNDLE="$app_bundle"
python - <<'PY'
import os
from pathlib import Path

bundle = Path(os.environ["LABINTERFACE_APP_BUNDLE"])
frameworks = bundle / "Contents" / "Frameworks"
for name in ("Tcl", "Tk"):
    matches = [path for path in frameworks.rglob(name) if path.is_file()]
    if not matches:
        raise SystemExit(f"Missing bundled {name} framework binary under {frameworks}.")
    print(f"Bundled {name}: {matches[0]}")
for asset in ("imports/plotly_web/figure.html", "imports/plotly_web/figure.js",
              "plotly/package_data/plotly.min.js"):
    if not any(bundle.glob("Contents/**/" + asset)):
        raise SystemExit("Missing bundled graph asset: " + asset)
if not any(bundle.glob("Contents/**/tkwry/_core*.so")):
    raise SystemExit("Missing tkwry native extension.")
PY

# Run the frozen executable, not just an import of the Python sources. This
# exercises bundled Tk/Matplotlib/native dependencies and real button callbacks.
export LABINTERFACE_SMOKE_BINARY="$app_binary"
export LABINTERFACE_BUILD_DIAGNOSTICS="${LABINTERFACE_BUILD_DIAGNOSTICS:-$app_root/dist/diagnostics}"
python - <<'PY'
import json
import os
from pathlib import Path
import subprocess

folder = Path(os.environ["LABINTERFACE_BUILD_DIAGNOSTICS"]) / "frozen"
folder.mkdir(parents=True, exist_ok=True)
report = folder / "report.json"
env = dict(os.environ, LABINTERFACE_LOG_DIR=str(folder / "logs"))
result = subprocess.run(
    [os.environ["LABINTERFACE_SMOKE_BINARY"], "--smoke-test", "--smoke-output", str(report)],
    cwd=folder, env=env, capture_output=True, text=True, timeout=120,
)
if result.stdout:
    print(result.stdout)
if result.stderr:
    print(result.stderr)
for log in (folder / "logs").glob("*.log"):
    print(log.name + ":\n" + log.read_text(errors="replace"))
if result.returncode or not report.is_file():
    raise SystemExit("The frozen macOS application failed its runtime smoke test.")
data = json.loads(report.read_text())
print(json.dumps(data, indent=2))
required = ("success", "frozen", "plotly_png", "plotly_stacked_png", "tkwry_core_available",
            "plotly_javascript_available", "plotly_assets_cleaned", "sdt_reader_available")
if (not all(data.get(key) for key in required)
        or data.get("backend", "").lower() != "agg"
        or data.get("renderer") != "Plotly"):
    raise SystemExit("The frozen application did not complete the expected checks.")
PY

codesign --verify --deep --strict --verbose=2 "$app_bundle"
rm -f "$archive"
ditto -c -k --sequesterRsrc --keepParent "$app_bundle" "$archive"

echo "Created $archive"
