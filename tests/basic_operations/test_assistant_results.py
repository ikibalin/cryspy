"""Long results of the tools given to a model in parts and read again
with the tool read_result (cryspy/assistant/results.py)."""
import pytest

from cryspy import call_assistant_tool
from cryspy.assistant import give_result, keep_result, results, shorten_observation

TABLE = "\n".join(f"reflection {ind:} : {ind % 7:} 0 {ind % 3:}  I = {10 * ind:}" for ind in range(1, 201))


@pytest.fixture(autouse=True)
def new_store(monkeypatch):
    monkeypatch.setattr(results, "RESULTS", results.ResultStore())


def test_short_result_is_given_whole_and_not_kept():
    assert give_result("calculate", "chi_sq = 1.2", 1000) == "chi_sq = 1.2"
    assert len(results.RESULTS.d_result) == 0


def test_long_result_is_cut_at_a_line_with_the_notice():
    text = give_result("refine", TABLE, 1500)
    assert len(text) <= 1500
    l_line = text.split("\n")
    assert all(line in TABLE.split("\n") for line in l_line[:-1])
    assert l_line[-1].startswith("[... ") and 'read_result id "r1" from_line' in l_line[-1]


def test_reading_the_parts_gives_the_whole_result():
    give_result("refine", TABLE, 1500)
    l_read, from_line = [], 1
    while True:
        answer = call_assistant_tool(None, "read_result", {"id": "r1", "from_line": from_line})
        assert not answer["flag_error"]
        l_line = answer["text"].split("\n")[1:]  # the first line is the head
        if l_line[-1].startswith("[... "):
            from_line = int(l_line[-1].split("from_line ")[1].split(",")[0])
            l_line = l_line[:-1]
            l_read.extend(l_line)
        else:
            l_read.extend(l_line)
            break
    assert "\n".join(l_read) == TABLE


def test_lines_with_the_words_are_numbered():
    result_id = keep_result("refine", TABLE)
    text = call_assistant_tool(None, "read_result", {"id": f"[{result_id:}]", "words": "1990"})["text"]
    assert "199: reflection 199 : 3 0 1  I = 1990" in text
    text = call_assistant_tool(None, "read_result", {"id": result_id, "words": "nothing_like_this"})["text"]
    assert text.startswith("No line of r1")


def test_unknown_id_names_the_kept_results():
    keep_result("refine", TABLE)
    answer = call_assistant_tool(None, "read_result", {"id": "r9"})
    assert answer["flag_error"] and "r1 (refine)" in answer["text"]


def test_only_the_newest_results_are_kept():
    store = results.ResultStore(n_keep=2)
    for ind in range(3):
        store.add("refine", f"result {ind:}")
    assert store.get("r1") is None and store.get("R3") == ("refine", "result 2")


def test_shortened_observation_says_how_to_read_it_again():
    message = "Result of refine [r4]:\n" + TABLE
    text = shorten_observation(message, 300)
    assert text.startswith(message[:300]) and text.endswith('read_result id "r4" to read it again]')
    assert shorten_observation("Result of calculate:\n" + TABLE, 300).endswith("[...shortened:]")
    assert shorten_observation("short", 300) == "short"


def test_a_long_line_is_read_in_pieces():
    text = " ".join(f"value_{ind:}" for ind in range(600))  # one line of about 5000 characters
    shown = give_result("show_item", text, 1500)
    assert 'read_result id "r1" from_line 2' in shown
    l_piece = [call_assistant_tool(None, "read_result", {"id": "r1", "from_line": ind})["text"].split("\n")[1]
               for ind in range(1, 7)]
    assert "".join(l_piece) == text


def test_a_part_read_fits_in_its_window():
    result_id = keep_result("refine", TABLE)
    for arguments in ({"id": result_id}, {"id": result_id, "words": "reflection"}):
        assert len(call_assistant_tool(None, "read_result", arguments)["text"]) <= results.N_MAX_READ
