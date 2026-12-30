"""The English texts the program can write beside a result, read from its own source."""

import ast
import re
from collections.abc import Iterator
from functools import cache
from itertools import islice, product
from pathlib import Path

import genokeeper
from genokeeper.genelists import load_screen_genes
from genokeeper.prs.scores import load_research_scores, load_scores
from genokeeper.sources.repeats import CFTR_5T_BOTH, CFTR_5T_ONE

ROOT = Path(genokeeper.__file__).parent
# Where notes are written. A new module of these folders is read too.
WRITERS = (
    *("evidence/*.py", "sources/*.py", "genotype/*.py", "repeats/not_covered.py"),
    *("genelists.py", "mito.py", "sex.py", "insertions.py", "pgx/hla_typing.py"),
    "deletions/screen.py",
)
# Of a calibration's texts only what it withholds a result with is a note, and the command.
WITHHOLD = ("not covered: ", "not assessed: ", "run `genokeeper calibrate --platform")
# A call whose text is no note: a log line, a query, a pattern, a file's own wording.
ASIDE = {
    *("debug", "info", "warning", "error", "exception", "print", "execute", "compile"),
    *("NotCovered", "_inserted", "_risk"),
    *("match", "search", "fullmatch", "finditer", "findall", "startswith", "endswith"),
    *(
        "add_argument",
        "ArgumentParser",
        "removeprefix",
        "removesuffix",
        "split",
        "sub",
        "replace",
        "get",
        "read_text",
    ),
}
# Texts that are no note but a name, a tool's version, a part of a sentence or a word only the
# program reads: told by where they stand, so that a new version or condition fails nothing.
NO_NOTE = re.compile(
    r"\w*VERSION|SOURCE_LEVEL|source_level|source_id|help|doing|be|end"
    r"|\w*CONDITIONS?|condition|\w*NOT_COVERED_DEPTH|nouns?|inheritance|describe|uncovered"
    r"|TITLES|_VALIDITY_RANK|LEVEL_WORDS|LESS|MORE|NOT_A_TREATMENT|_RELATED|_ABSENT|_SHOWS"
    r"|LARGE_WITHHELD|NAMED_AGAIN|NO_EXON|SAME_POSITION|DROP_REASONS|_litvar_problem"
    r"|_RFC1_SEEN|_RFC1_UNCLEAR|CFTR_5T_ONE|CFTR_5T_BOTH|MONSUUR|GILBERT_SOURCE|_mc1r"
)
VALUE = "{}"
# A placeholder that holds words and no value, with what it can be.
WORDS = {"{be}": ("is", "may be"), "{effect}": (CFTR_5T_ONE, CFTR_5T_BOTH)}


@cache
def _tree(path: Path) -> ast.Module:
    return ast.parse(path.read_text("utf-8"))


@cache
def _constants(path: Path) -> dict[str, tuple[Path, ast.expr]]:
    """The names a module gives a value or imports from another of the package."""
    found: dict[str, tuple[Path, ast.expr]] = {}
    for node in _tree(path).body:
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith(
            "genokeeper."
        ):
            other = ROOT.joinpath(*str(node.module).split(".")[1:]).with_suffix(".py")
            if other.exists() and other != path:
                theirs = _constants(other)
                found |= {
                    a.asname or a.name: theirs[a.name]
                    for a in node.names
                    if a.name in theirs
                }
        elif isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            found[node.targets[0].id] = (path, node.value)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            found[node.target.id] = (path, node.value or node.target)
    return found


def _put(template: str, values: tuple[str, ...]) -> str:
    left = iter(values)
    return re.sub(r"\{\w*\}", lambda _: next(left, VALUE), template)


@cache
def _given() -> dict[str, list[str]]:
    """What the wordings of the structural screens fill their own fields with."""
    found: dict[str, list[str]] = {}
    for name in ("sources/deletions.py", "sources/cnv.py", "insertions.py"):
        path = ROOT / name
        for call in (n for n in ast.walk(_tree(path)) if isinstance(n, ast.Call)):
            for word in call.keywords:
                if word.arg in ("noun", "confirm_by"):
                    found.setdefault(word.arg, []).extend(_texts(word.value, path))
    return found


def _texts(node: ast.expr, path: Path) -> list[str]:
    """Every text `node` can be, a value known only at run time as `VALUE`; none where it
    is no text."""
    match node:
        case ast.Constant(value=str() | int() as value):
            return [str(value)]
        case ast.JoinedStr(values=parts):
            each = [_texts(part, path) or [VALUE] for part in parts]
            # A line of a report can join dozens of choices; a note has few.
            return list({"".join(one) for one in islice(product(*each), 256)})
        case ast.FormattedValue(value=value):
            return _texts(value, path)
        case ast.BinOp(left=left, op=ast.Add(), right=right):
            a, b = _texts(left, path), _texts(right, path)
            return [x + y for x, y in product(a or [VALUE], b or [VALUE])] if a or b else []  # fmt: skip
        case ast.IfExp(body=body, orelse=orelse):
            a, b = _texts(body, path), _texts(orelse, path)
            return [*(a or [VALUE]), *(b or [VALUE])] if a or b else []
        case ast.Name(id=name) if name in _constants(path) and not NO_NOTE.fullmatch(
            name
        ):
            where, value = _constants(path)[name]
            return _texts(value, where)
        case ast.Attribute(value=ast.Name(id="self"), attr=name):
            return _given().get(name, [])
        case ast.Call(func=ast.Attribute(value=template, attr="format"), args=args):
            each = [_texts(arg, path) or [VALUE] for arg in args]
            return [
                _put(text, values)
                for text in _texts(template, path)
                for values in product(*each)
            ]
        case _:
            return []


def _written(node: ast.AST, path: Path) -> Iterator[str]:
    """The texts under `node`, without docstrings, refusals and calls that show nothing."""
    if isinstance(node, ast.Raise | ast.Assert | ast.Compare | ast.Import):
        return
    if isinstance(node, ast.Call):
        own = node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", "")  # fmt: skip
        if own in ASIDE:
            return
    match node:
        case (
            ast.FunctionDef(name=name)
            | ast.keyword(arg=str(name))
            | ast.Assign(targets=[ast.Name(id=name)])
            | ast.Assign(targets=[ast.Tuple(elts=[ast.Name(id=name), *_])])
            | ast.AnnAssign(target=ast.Name(id=name))
        ) if NO_NOTE.fullmatch(name):
            return
    if isinstance(node, ast.expr) and (texts := _texts(node, path)):
        yield from texts
        return
    for child in ast.iter_child_nodes(node):
        if isinstance(child, ast.Expr) and isinstance(child.value, ast.Constant):
            continue
        yield from _written(child, path)


def of_one_score() -> set[str]:
    """What a score's row says of that score alone: English on every page (BR-303)."""
    scores = load_scores()
    own = {why for score in scores for _, _, why in score.uncounted_evaluations}
    own |= {
        text for score in scores for text in (score.caution, score.exact_test) if text
    }
    return own | {score.why for score in load_research_scores()}


def _tables() -> Iterator[str]:
    for gene in load_screen_genes().values():
        if gene.one_is_enough:
            yield from filter(None, (gene.reason, gene.milder, gene.two_copies))
    yield from of_one_score()
    traits = ROOT.joinpath("resources/traits/traits.tsv").read_text("utf-8")
    lines = [line.split("\t") for line in traits.splitlines() if line[:1] != "#"]
    for name in ("none", "one", "two", "note"):
        at = lines[0].index(name)
        yield from (line[at] for line in lines[1:])


def templates() -> list[str]:
    """Each text of two words or more the `WRITERS` hold, `{}` for its values."""
    texts = set(_tables())
    for pattern in WRITERS:
        for path in sorted(ROOT.glob(pattern)):
            texts.update(_written(_tree(path), path))
    for path in sorted(ROOT.glob("calibrate/*.py")):
        texts.update(t for t in _written(_tree(path), path) if t.startswith(WITHHOLD))
    for word, own in WORDS.items():
        texts = {text.replace(word, one) for text in texts for one in own}
    whole = {re.sub(r"\{[^{}]*\}", VALUE, text) for text in texts}
    return sorted(text for text in whole if " " in text and "\n" not in text and not text.startswith("# ") and re.search(r"\b[a-z]{2,}\b", text))  # fmt: skip


def left_in_english() -> set[str]:
    """The named list of the texts without a Russian one (BR-303)."""
    text = Path(__file__).with_name("notes_in_english.txt").read_text("utf-8")
    return {line for line in text.splitlines() if line and not line.startswith("# ")}
