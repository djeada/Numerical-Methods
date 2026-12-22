"""Check the notes and notebooks for the mistakes that are easy to miss by eye.

    python tools/check_docs.py                 # everything
    python tools/check_docs.py 3_diff 3_deriv  # only paths containing these strings

Notes: repository links resolve, every plot is used, code fences and $$ blocks
balance, $$ stands on its own line, and formulas are written so that GitHub
renders them. Notebooks: valid, executed top to bottom,
free of error output, and explained in Markdown.
"""

import json
import re
import sys
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parent.parent
OWN = re.compile(
    r"https://(?:github\.com/djeada/Numerical-Methods/(?:raw/refs/heads|blob|raw|tree)"
    r"|raw\.githubusercontent\.com/djeada/Numerical-Methods(?:/refs/heads)?)/master/([^)\s\"#]+)"
)
# GitHub reads $...$ and $$...$$ as Markdown first: "\\" and "\," lose a backslash there
# and "*" may start emphasis. Inside ```math fences nothing is touched.
MANGLED = re.compile(r"\\[!-/:-@\[-`{-~]|\*")
BREAK_BEFORE_RULE = re.compile(r"\\\\\s*\n\s*\\hline")
INLINE = re.compile(r"(?<![\\$])\$(?![$`])([^$]+?)(?<!\\)\$")
RELATIVE = re.compile(r"\]\((?!https?:|#|mailto:)([^)\s]+)\)")


def check_note(path):
    text = path.read_text()
    for target in OWN.findall(text):
        if not (ROOT / unquote(target)).exists():
            yield f"link to missing file: {target}"
    if "\\operatorname" in text:
        yield "GitHub does not allow \\operatorname: use \\mathrm"
    if BREAK_BEFORE_RULE.search(text):
        yield "GitHub needs \\hline on the same line as the row break before it"
    prose, in_code, in_math = [], False, False
    for number, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        if "$$" in line:
            if line.strip() != "$$":
                yield f"line {number}: $$ must stand on its own line"
            in_math = not in_math
            continue
        if in_math and MANGLED.search(line):
            yield f"line {number}: GitHub garbles this formula: use a ```math fence"
        if not in_math:
            prose.append(line)
            for formula in INLINE.findall(re.sub(r"`[^`]*`", "", line)):
                if MANGLED.search(formula) or "&" in formula:
                    yield f"line {number}: GitHub garbles ${formula}$: write \\thinspace, \\ast or \\lbrace, and show matrices in a ```math fence"
            if len(re.findall(r"(?<!\\)\$", re.sub(r"`[^`]*`", "", line))) % 2:
                yield f"line {number}: unbalanced inline $"
    if in_code:
        yield "unclosed code fence"
    if in_math:
        yield "unclosed $$ block"
    for target in RELATIVE.findall("\n".join(prose)):
        yield f"relative link (use an absolute GitHub link): {target}"
    if "![" not in text:
        yield "no figure"


def check_readme(path):
    text = path.read_text()
    for target in RELATIVE.findall(text) + re.findall(r'(?:href|src)="(?!https?:)([^"]+)"', text):
        if not (ROOT / unquote(target)).exists():
            yield f"link to missing file: {target}"


def check_notebook(path):
    cells = json.loads(path.read_text())["cells"]
    code = [c for c in cells if c["cell_type"] == "code" and "".join(c["source"]).strip()]
    if len(cells) - len(code) < 3:
        yield "fewer than three Markdown cells"
    if [c["execution_count"] for c in code] != list(range(1, len(code) + 1)):
        yield "not executed cleanly from top to bottom"
    for cell in code:
        images = [o for o in cell["outputs"] if "image/png" in o.get("data", {})]
        if "plt.show()" in "".join(cell["source"]) and not images:
            yield "a cell calls plt.show() but has no figure (executed with MPLBACKEND=Agg?)"
        for output in cell["outputs"]:
            if output["output_type"] == "error":
                yield f"error output: {output['ename']}"
            if output.get("name") == "stderr":
                yield f"stderr output: {''.join(output['text'])[:80]!r}"


def main(filters):
    def wanted(path):
        name = str(path.relative_to(ROOT))
        return not filters or any(f in name for f in filters)

    notes = [p for p in sorted((ROOT / "notes").glob("*/*.md"))]
    books = [p for d in ("src", "notes") for p in sorted((ROOT / d).rglob("*.ipynb"))]
    books = [p for p in books if ".ipynb_checkpoints" not in p.parts]
    problems = [
        (p, message)
        for paths, check in (([ROOT / "README.md"], check_readme), (notes, check_note), (books, check_notebook))
        for p in filter(wanted, paths)
        for message in check(p)
    ]
    every_note = "\n".join(p.read_text() for p in notes)
    for plot in sorted((ROOT / "notes").glob("*/resources/plots/*")):
        if wanted(plot) and f"/{plot.name}" not in every_note:
            problems.append((plot, "plot is not used in any note"))
    for path, message in problems:
        print(f"{path.relative_to(ROOT)}: {message}")
    print(f"{len(problems)} problem(s)")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
