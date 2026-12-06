#!/bin/sh
set -eu
DEMO_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DEMO_ROOT"
DEMO_PYTHON=${DEMO_PYTHON:-3.11}
demo_existing=${DEMO_ENV:-}
# Bootstrap only: the Python helper selects the actual environment manager.
for demo_python in "${demo_existing:+$demo_existing/bin/python}" python3 python python3.15 python3.14 python3.13 python3.12 python3.11; do
    [ -n "$demo_python" ] || continue
    if "$demo_python" -c 'import sys; sys.exit(sys.version_info < (3,11))' 2>/dev/null; then
        exec "$demo_python" "$DEMO_ROOT/.demo.py" "$@"
    fi
done
if command -v uv >/dev/null 2>&1; then
    if uv python install "$DEMO_PYTHON"; then
        demo_python=$(uv python find "$DEMO_PYTHON")
        exec "$demo_python" "$DEMO_ROOT/.demo.py" "$@"
    fi
fi
if command -v pixi >/dev/null 2>&1; then
    if demo_python=$(pixi exec --spec "python=$DEMO_PYTHON" --spec pip -- python -c 'import sys; print(sys.executable)'); then
        exec "$demo_python" "$DEMO_ROOT/.demo.py" "$@"
    fi
fi
if command -v conda >/dev/null 2>&1; then
    if conda create --yes --prefix "$DEMO_ROOT/.demo/bootstrap" "python=$DEMO_PYTHON" pip; then
        exec "$DEMO_ROOT/.demo/bootstrap/bin/python" "$DEMO_ROOT/.demo.py" "$@"
    fi
fi
mkdir -p "$DEMO_ROOT/.demo/tools"
demo_installer="$DEMO_ROOT/.demo/tools/install-uv.sh"
if command -v curl >/dev/null 2>&1; then
    curl -fLsS https://astral.sh/uv/install.sh -o "$demo_installer"
elif command -v wget >/dev/null 2>&1; then
    wget -q https://astral.sh/uv/install.sh -O "$demo_installer"
else
    echo 'Cannot install uv: curl or wget is required.' >&2
    exit 1
fi
UV_UNMANAGED_INSTALL="$DEMO_ROOT/.demo/tools" sh "$demo_installer"
"$DEMO_ROOT/.demo/tools/uv" python install "$DEMO_PYTHON"
demo_python=$("$DEMO_ROOT/.demo/tools/uv" python find "$DEMO_PYTHON")
PATH="$DEMO_ROOT/.demo/tools:$PATH"
export PATH
exec "$demo_python" "$DEMO_ROOT/.demo.py" "$@"
