"""Execute notebooks in place, from their own folders, as a reader would.

    python tools/run_notebooks.py                 # every notebook under src/
    python tools/run_notebooks.py 3_derivatives   # only matching paths

Needs ``pip install nbformat nbclient ipykernel``.
"""

import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parent.parent


def run(path):
    book = nbformat.read(path, as_version=4)
    NotebookClient(
        book,
        timeout=300,
        kernel_name="python3",
        resources={"metadata": {"path": str(path.parent)}},
    ).execute()
    for cell in book.cells:
        cell.metadata.pop("execution", None)  # timestamps only add diff noise
    nbformat.write(book, path)


if __name__ == "__main__":
    for notebook in sorted((ROOT / "src").rglob("*.ipynb")):
        name = str(notebook.relative_to(ROOT))
        if ".ipynb_checkpoints" in name:
            continue
        if len(sys.argv) == 1 or any(f in name for f in sys.argv[1:]):
            print(name, flush=True)
            run(notebook)
