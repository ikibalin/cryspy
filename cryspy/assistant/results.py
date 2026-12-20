"""Long results of the tools given to a model in parts.

The context of a small model is short, so a program that runs the
assistant (CrysPy Editor, PyColl5) gives the result of a tool in a window
of a few thousand characters. A longer result is not cut blindly: it is
kept whole under an id (r1, r2, ...), the model gets its start, cut at the
end of a line, and a last line that says how many lines are left and how
to read them with the tool read_result (from a line, or only the lines
with some words). So the model knows that it did not see everything and
reads exactly the part it needs; the window stays small.

PyColl5 has the same module (PyColl5/assistant_results.py) for its own
tools, as it runs without CrysPy: keep them alike.
"""
import collections
import re

N_KEEP_RESULTS = 40  # long results kept for read_result (the oldest are forgotten)
N_MAX_READ = 1300  # characters of a part given by read_result (fits the window of an agent loop)
N_MAX_LINE = 1000  # characters of a line: a longer one is read in pieces of this length (numbered as lines)
N_NOTICE = 200  # characters of the window left for the notice of the lines not shown
RE_RESULT_ID = re.compile(r"\[(r\d+)\]")


class ResultStore:
    """The long results of a session: id -> (tool, text), the newest last."""

    def __init__(self, n_keep: int = N_KEEP_RESULTS):
        self.n_keep = n_keep
        self.d_result: collections.OrderedDict[str, tuple[str, str]] = collections.OrderedDict()
        self.n_added = 0

    def add(self, action: str, text: str) -> str:
        """Keep the text, return its id."""
        self.n_added += 1
        result_id = f"r{self.n_added:}"
        self.d_result[result_id] = (str(action), str(text))
        while len(self.d_result) > self.n_keep:
            self.d_result.popitem(last=False)
        return result_id

    def get(self, result_id: str) -> tuple[str, str] | None:
        """(tool, text) of the id; None when it is not kept."""
        return self.d_result.get(normalize_id(result_id))


RESULTS = ResultStore()  # of the session of the assistant


def normalize_id(result_id) -> str:
    """'[R5]', ' r5 ', '"r5"' -> 'r5'."""
    return str(result_id).strip().strip("[]\"'").strip().lower()


def split_lines(text: str) -> list[str]:
    """The lines of the text, those longer than N_MAX_LINE split into
    pieces (at a space when there is one), so that every part can be read."""
    l_line = []
    for line in str(text).split("\n"):
        while len(line) > N_MAX_LINE:
            n_cut = line.rfind(" ", N_MAX_LINE // 2, N_MAX_LINE) + 1 or N_MAX_LINE
            l_line.append(line[:n_cut])
            line = line[n_cut:]
        l_line.append(line)
    return l_line


def form_notice(result_id: str, n_shown: int, n_total: int) -> str:
    """The last line of a result given in part."""
    return (f"[... {n_total - n_shown:} more lines of {n_total:} not shown: read_result id \"{result_id:}\" "
            f"from_line {n_shown + 1:}, or words \"<words>\" for the lines with them]")


def take_lines(l_line: list[str], n_max: int) -> int:
    """How many lines of l_line fit in n_max characters (at least one)."""
    n_char = 0
    for ind, line in enumerate(l_line):
        n_char += len(line) + 1
        if n_char > n_max:
            return max(ind, 1)
    return len(l_line)


def form_part(l_line: list[str], n_first: int, n_max: int, result_id: str, n_total: int,
              l_number: list[int] | None = None) -> str:
    """Lines from the index n_first that fit in n_max, with the notice
    when some are left; l_number: the numbers (from 1) of the lines in the
    whole result, written before them (lines chosen by words)."""
    l_rest = l_line[n_first:]
    if l_number is not None:
        l_rest = [f"{l_number[n_first + ind]:}: {line:}" for ind, line in enumerate(l_rest)]
    n_fit = take_lines(l_rest, n_max)
    l_part = l_rest[:n_fit]
    if l_part and len(l_part[0]) > n_max:  # one line longer than the window
        l_part[0] = l_part[0][:n_max] + " ..."
    s_part = "\n".join(l_part)
    n_shown = n_first + n_fit
    if n_shown < len(l_line):
        if l_number is None:
            s_part += "\n" + form_notice(result_id, n_shown, n_total)
        else:
            s_part += (f"\n[... {len(l_line) - n_shown:} more lines with these words: read_result id "
                       f"\"{result_id:}\" from_line {l_number[n_shown]:} with the same words]")
    return s_part


def keep_result(action: str, text: str) -> str:
    """Keep a long result of a tool for read_result and give its id.

    An agent keeps a result that it shows shortened (now or later, as an
    older step) and writes the id next to it ("Result of refine [r3]:"),
    so that the model can read it again with read_result. The newest
    N_KEEP_RESULTS results are kept.

    Parameters
    ----------
    action : str
        Name of the tool that gave the result.
    text : str
        The whole result.

    Returns
    -------
    str
        The id of the result: "r1", "r2", ...
    """
    return RESULTS.add(action, text)


def give_result(action: str, text: str, n_max: int, result_id: str = "") -> str:
    """Give the result of a tool to a model in at most n_max characters.

    A result that fits is given whole. A longer one is kept (keep_result,
    unless result_id names it already) and given from its start, cut at the
    end of a line, with a last line that says how many lines are left and
    how to read them with the tool read_result.

    Parameters
    ----------
    action : str
        Name of the tool that gave the result.
    text : str
        The whole result.
    n_max : int
        Characters of the window of the model for this result.
    result_id : str
        Id of the result when it is already kept ("" keeps it when needed).

    Returns
    -------
    str
        The text for the model.
    """
    text = str(text)
    if len(text) <= n_max:
        return text
    result_id = result_id or keep_result(action, text)
    l_line = split_lines(text)
    return form_part(l_line, 0, max(n_max - N_NOTICE, 100), result_id, len(l_line))


def shorten_observation(text: str, n_max: int) -> str:
    """Shorten an older result in the messages of a model to n_max characters.

    Its start is kept; when its first line names the id of a kept result
    ("Result of refine [r3]:"), the last line says how to read it again
    with read_result.

    Parameters
    ----------
    text : str
        The message with the result.
    n_max : int
        Characters kept.

    Returns
    -------
    str
        The shortened message (the same when it fits).
    """
    if len(text) <= n_max:
        return text
    match = RE_RESULT_ID.search(text.split("\n", 1)[0])
    s_again = f" read_result id \"{match.group(1):}\" to read it again" if match else ""
    return text[:n_max] + f"\n[...shortened:{s_again:}]"


def read_text(text: str, result_id: str, from_line: int = 1, words: str = "", n_max: int = N_MAX_READ) -> str:
    """A part of a long text, at most n_max characters with its head and
    notice: from the line from_line (from 1), or only the lines with one of
    the words (case not counted), from from_line."""
    l_line = split_lines(text)
    n_total = len(l_line)
    i_first = min(max(int(from_line), 1), n_total) - 1
    l_word = [word.lower() for word in str(words or "").replace(",", " ").split()]
    if l_word:
        l_number = [ind + 1 for ind, line in enumerate(l_line)
                    if ind >= i_first and any(word in line.lower() for word in l_word)]
        if not l_number:
            return (f"No line of {result_id:} from line {i_first + 1:} has {', '.join(l_word):} "
                    f"({n_total:} lines).")
        head = f"Lines of {result_id:} with {', '.join(l_word):} ({len(l_number):} of {n_total:} lines):"
        return head + "\n" + form_part([l_line[ind - 1] for ind in l_number], 0, n_max - len(head) - N_NOTICE,
                                       result_id, n_total, l_number)
    head = f"{result_id:}, lines {i_first + 1:}.. of {n_total:}:"
    return head + "\n" + form_part(l_line, i_first, n_max - len(head) - N_NOTICE, result_id, n_total)


def tool_read_result(cryspy_object, id: str, from_line: int = 1, words: str = "") -> str:  # noqa: A002 (the name the model sees)
    """The tool read_result: a part of a kept long result."""
    found = RESULTS.get(id)
    if found is None:
        l_kept = [f"{result_id:} ({action:})" for result_id, (action, _) in RESULTS.d_result.items()]
        s_kept = ", ".join(l_kept[-10:]) if l_kept else "none"
        return f"Error: no kept result \"{id:}\". Kept results, the newest last: {s_kept:}."
    if isinstance(words, (list, tuple)):
        words = " ".join(str(word) for word in words)
    return read_text(found[1], normalize_id(id), from_line=from_line, words=words)
