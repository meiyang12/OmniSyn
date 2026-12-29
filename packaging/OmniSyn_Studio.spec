# -*- mode: python ; coding: utf-8 -*-
"""Lean PyInstaller spec for OmniSyn Studio (Windows 64-bit).

Build fast-start portable folder (recommended, opens in ~2s):
    pyinstaller --clean --noconfirm packaging/OmniSyn_Studio.spec

Build single-file OmniSyn_Studio.exe:
    $env:OMNISYN_ONEFILE='1'; pyinstaller --clean --noconfirm packaging/OmniSyn_Studio.spec
"""

import os
from pathlib import Path
from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs, collect_submodules

ROOT = Path(SPECPATH).parent.resolve()
ONEFILE = os.environ.get("OMNISYN_ONEFILE", "0") == "1"

datas = []
binaries = []
hiddenimports = [
    "omnisyn",
    "omnisyn.cli",
    "omnisyn.gui.studio",
    "omnisyn.gui.demo_data",
    "matplotlib.backends.backend_agg",
    "matplotlib.backends.backend_svg",
    "matplotlib.backends.backend_pdf",
    "sklearn.mixture",
    "sklearn.utils._typedefs",
    "sklearn.neighbors._partition_nodes",
]

# Collect required Numba / llvmlite runtime libraries & optional bundled Windows diamond.exe
binaries += collect_dynamic_libs("llvmlite")
_BUNDLED_DIAMOND = ROOT / "bin" / "diamond.exe"
if _BUNDLED_DIAMOND.is_file():
    binaries.append((str(_BUNDLED_DIAMOND), "bin"))
datas += collect_data_files("matplotlib", includes=["mpl-data/**"])
hiddenimports += collect_submodules("numba.core.typing")

# Exclude heavy unrelated Anaconda packages & unused Qt modules to keep bundle lean!
excludes = [
    "PyQt5",
    "PyQt6",
    "tkinter",
    "IPython",
    "ipykernel",
    "jupyter",
    "jupyter_client",
    "jupyter_core",
    "notebook",
    "nbconvert",
    "nbformat",
    "streamlit",
    "torch",
    "torchvision",
    "torchaudio",
    "transformers",
    "tensorflow",
    "cv2",
    "plotly",
    "bokeh",
    "dask",
    "distributed",
    "pytest",
    "panel",
    "holoviews",
    "hvplot",
    "param",
    "pyviz_comms",
    "narwhals",
    "altair",
    "seaborn",
    "pyarrow",
    "fastparquet",
    "openpyxl",
    "xlsxwriter",
    "xlrd",
    "lxml",
    "bs4",
    "html5lib",
    "sqlalchemy",
    "psycopg2",
    "pymysql",
    "fsspec",
    "s3fs",
    "gcsfs",
    "boto3",
    "botocore",
    "aiohttp",
    "tornado",
    "zmq",
    "nltk",
    "spacy",
    "statsmodels",
    "sympy",
    "numexpr",
    "tables",
    "h5py",
    "xarray",
    "netCDF4",
    "sphinx",
    "docutils",
    "babel",
    "markdown",
    "cryptography",
    "openssl",
    "requests",
    "urllib3",
    "certifi",
    "charset_normalizer",
    "cffi",
    "pycparser",
    "cython",
    "Cython",
    "mypy",
    "black",
    "flake8",
    "pylint",
    "spyder",
    "qtpy",
    "PySide6.QtWebEngine",
    "PySide6.QtWebEngineCore",
    "PySide6.QtWebEngineWidgets",
    "PySide6.Qt3DCore",
    "PySide6.Qt3DRender",
    "PySide6.Qt3DInput",
    "PySide6.Qt3DLogic",
    "PySide6.Qt3DAnimation",
    "PySide6.Qt3DExtras",
    "PySide6.QtQml",
    "PySide6.QtQuick",
    "PySide6.QtQuickWidgets",
    "PySide6.QtMultimedia",
    "PySide6.QtMultimediaWidgets",
    "PySide6.QtBluetooth",
    "PySide6.QtCharts",
    "PySide6.QtDataVisualization",
    "PySide6.QtDesigner",
    "PySide6.QtHelp",
    "PySide6.QtLocation",
    "PySide6.QtNetwork",
    "PySide6.QtNfc",
    "PySide6.QtOpenGL",
    "PySide6.QtOpenGLWidgets",
    "PySide6.QtPositioning",
    "PySide6.QtPrintSupport",
    "PySide6.QtRemoteObjects",
    "PySide6.QtScxml",
    "PySide6.QtSensors",
    "PySide6.QtSerialPort",
    "PySide6.QtSql",
    "PySide6.QtStateMachine",

    "PySide6.QtSvgWidgets",
    "PySide6.QtTest",
    "PySide6.QtTextToSpeech",
    "PySide6.QtWebChannel",
    "PySide6.QtWebSockets",
    "PySide6.QtXml",
]

a = Analysis(
    [str(ROOT / "packaging" / "entry_studio.py")],
    pathex=[str(ROOT)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
)

# Filter out redundant huge Qt DLLs that PyInstaller may still pull transitively
_DROP_DLL_PREFIXES = (
    "qt6webengine",
    "qt6quick",
    "qt6qml",
    "qt63d",
    "qt6multimedia",
    "qt6designer",
    "qt6pdf",
    "qt6charts",
    "qt6network",
    "qt6sql",
    "qt6opengl",
    "opengl32sw",
    "d3dcompiler",
)
a.binaries = [
    b for b in a.binaries
    if not Path(b[0]).name.lower().startswith(_DROP_DLL_PREFIXES)
]

pyz = PYZ(a.pure)

_ICON_PATH = ROOT / "packaging" / "omnisyn.ico"
_ICON_ARG = str(_ICON_PATH) if _ICON_PATH.is_file() else None

if ONEFILE:
    exe = EXE(
        pyz,
        a.scripts,
        a.binaries,
        a.datas,
        [],
        name="OmniSyn_Studio",
        icon=_ICON_ARG,
        debug=False,
        bootloader_ignore_signals=False,
        strip=False,
        upx=False,
        console=False,
        disable_windowed_traceback=False,
    )
else:
    exe = EXE(
        pyz,
        a.scripts,
        [],
        exclude_binaries=True,
        name="OmniSyn_Studio",
        icon=_ICON_ARG,
        debug=False,
        bootloader_ignore_signals=False,
        strip=False,
        upx=False,
        console=False,
        disable_windowed_traceback=False,
    )
    coll = COLLECT(
        exe,
        a.binaries,
        a.datas,
        strip=False,
        upx=False,
        name="OmniSyn_Studio",
    )
