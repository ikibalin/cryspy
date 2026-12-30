"""
Functions to work with strings.
"""

import re
from fractions import Fraction

import numpy


def ciftext_to_html(text: str) -> str:
    """CIF text as HTML: comment lines become headings, lines are joined by <br>.

    Lines starting with "#", "##" and "###" become <h1>, <h2> and <h3>.

    Parameters
    ----------
    text : str
        The CIF text.

    Returns
    -------
    str
        The HTML text.
    """
    l_text_new = []
    for line in text.split("\n"):
        if line.strip().startswith("###"):
            line_new = f"<h3>{line:}</h3>"
        elif line.strip().startswith("##"):
            line_new = f"<h2>{line:}</h2>"
        elif line.strip().startswith("#"):
            line_new = f"<h1>{line:}</h1>"
        else:
            line_new = line
        l_text_new.append(line_new)
    text_html = "<br>".join(l_text_new)
    return text_html


def find_prefix(*argv) -> str:
    """Find prefix

    Example 1 (trivial)
    -------------------

    loop_
    _atom_site_label
    _atom_site_fract_x
    _atom_site_fract_y

    Output: "_atom_site"

    Example 2 (not trivial)
    -----------------------
    loop_
        _geom_torsion
        _geom_torsion_atom_site_label_1
        _geom_torsion_atom_site_label_2

    Output: "_geom_torsion"
    (name for item "geom_torsion" is label)

    """
    c_string = common_string(*argv)
    ind_point = c_string.rfind(".")
    if ind_point != -1:
        prefix = c_string[:ind_point]
    elif ((len(argv) > 1) & (c_string in argv)):
        prefix = c_string
    else:
        ind_und = c_string.rfind("_")
        prefix = c_string[:ind_und]
    return prefix


def common_string(*argv) -> str:
    """Return common begining of input strings."""
    ls_out = []
    for args in zip(*argv):
        arg_1 = args[0]
        flag = all([arg == arg_1 for arg in args])
        if flag:
            ls_out.append(arg_1)
        else:
            break
    return "".join(ls_out)



def string_to_value_error_mark(string: str) -> tuple[float | None, float | None, str]:
    """
    Convert string to float and error.

    Parameters
    ----------
    string : str
        DESCRIPTION.

    Returns
    -------
    value : float
        Value.
    error : float
        Error.

    """
    value, error, mark = None, None, ""
    ind_1 = string.find("(")
    s_sigma = ""
    if string == ".":
        pass
    elif ind_1 != -1:
        ind_2 = string.find(")")
        if ind_2 > ind_1:
            s_sigma = string[(ind_1+1):ind_2]
            if not(s_sigma.isdigit()):
                s_sigma = ""
        str_1 = string.split("(")[0]
        value = float(str_1)
        mark = string[ind_2+1:].strip()
        if s_sigma != "":
            s_h = "".join(["0" if _h.isdigit() else _h for _h in
                           str_1[:-len(s_sigma)]])
            error = abs(float(s_h+s_sigma))
        else:
            error = 0.
    else:
        try:
            value = float(string)
        except ValueError:
            value = None
    return value, error, mark

def value_error_mark_to_string(value: float, error: float, mark: str) -> str:
    """Text of a value with its sigma in parentheses, as in CIF: 1.2346(23).

    The sigma keeps two significant digits and the value is rounded to the
    same decimal place; sigmas of 1 and more are written as integers, 123(12).

    Parameters
    ----------
    value : float
        The value; None gives ".".
    error : float
        Its sigma. 0 gives "1.2()" (a refined parameter without sigma), None
        the value alone, NaN or infinite the value with "()".
    mark : str
        Mark of the parameter written after the parentheses, as read by
        string_to_value_error_mark; empty for none.

    Returns
    -------
    str
        The text.
    """
    if value is None:
        return "."
    if error is not None and not (numpy.isfinite(value) and
                                  numpy.isfinite(error) and error >= 0.):
        # failed refinement (singular matrix) gives nan or inf: the sigma is
        # unknown, the parameter stays refined, the text stays readable
        return f"{value}(){mark.strip()}"
    if not((error == 0.) | (error is None)):
        val_hh = numpy.log10(error)
        n_power = int(val_hh)
        if val_hh <= 0:
            val_1 = numpy.round(value, decimals = -1*int(n_power)+2)
            val_2 = numpy.round(error, decimals = -1*int(n_power)+2)
            n_decimals = int(-n_power+2)
            s_sign = ""
            if val_1 < 0.:
                s_sign = "-"
            # format and round, never int(): 118.32 % 1 * 100 is 31.999...
            # and int() would write 118.31
            s_val_1 = f"{abs(val_1):.{n_decimals:}f}"
            val_2 = int(round(val_2*10**n_decimals))
            string = f"{s_sign:}{s_val_1:}({val_2:}){mark.strip():}"
        else:
            val_1 = numpy.round(value)
            val_2 = numpy.round(error)
            string = f"{int(val_1)}({int(val_2)}){mark.strip()}"
    elif (error == 0.):
        string = f"{value}(){mark.strip()}"
    else:
        string = f"{value}"
    return string


def transform_string_to_r_b(name: str, labels=("x", "y", "z")) -> tuple:
    """Rotation matrix and translation of a symmetry operation given as text.

    "x,-y,z+1/2" gives r = [[1, 0, 0], [0, -1, 0], [0, 0, 1]] and
    b = [0, 0, 1/2] as fractions (denominators up to 24).

    Parameters
    ----------
    name : str
        The operation, three expressions separated by commas, optionally in
        parentheses.
    labels : tuple of str
        Names of the coordinates in the expressions.

    Returns
    -------
    r : numpy.ndarray
        Matrix of Fraction, shape (3, len(labels)).
    b : numpy.ndarray
        Translation as Fraction, shape (3,).
    """
    l_name = "".join(name.strip().split()).lstrip("(").rstrip(")").split(",")
    rij, bi = [], []
    for _name in l_name:
        coefficients, offset = transform_string_to_digits(_name, labels)
        rij.append(coefficients)
        bi.append(offset)
    res_rij = numpy.array(rij, dtype=object)
    res_bi = numpy.array(bi, dtype=object)
    return res_rij, res_bi



def transform_string_to_digits(name: str, labels: tuple[str]):
    """Coefficients of the labels and the constant of a linear expression.

    Multiplication is implicit, division explicit, spaces are optional:
    transform_string_to_digits("-a+2x/7-0.7t+4", ("a", "x", "t")) gives
    ([-1, 2/7, -7/10], 4) as fractions (denominators up to 24).

    Parameters
    ----------
    name : str
        The expression.
    labels : tuple of str
        Names of the variables.

    Returns
    -------
    coefficients : list of Fraction
        Coefficient of every label, in the order of labels.
    offset : Fraction
        The constant term.
    """
    coefficients = []
    offset = Fraction(0, 1).limit_denominator(24)
    l_name = name.strip().replace(" ", "").replace("+", " +").replace("-", " -").split()
    for _label in labels:
        res = Fraction(0, 1).limit_denominator(24)
        for _name in l_name:
            if _label in _name:
                s_1 = _name.replace(_label, "").replace("+/", "+1/").replace("-/", "-1/")
                if s_1 == "":
                    s_1 = "1"
                if s_1.startswith("/"):
                    s_1 = "1" + s_1
                if s_1.endswith(("+", "-")):
                    s_1 = s_1 + "1"
                res += Fraction(s_1).limit_denominator(24)
        coefficients.append(res)
    res = Fraction(0, 1).limit_denominator(24)
    for _name in l_name:
        flag = all([_label not in _name for _label in labels])
        if flag:
            res += Fraction(_name).limit_denominator(24)
    offset = res
    return coefficients, offset


def transform_fraction_with_label_to_string(number: Fraction, label: str) -> str:
    """A coefficient times a label as text.

    (1/2, "x") gives "x/2", (-2, "y") gives "-2y", (1, "z") gives "z" and a
    zero coefficient gives "" (denominators up to 24).

    Parameters
    ----------
    number : Fraction or float
        The coefficient.
    label : str
        Name of the variable.

    Returns
    -------
    str
        The text.
    """
    if isinstance(number, Fraction):
        val = number
    else:
        val = Fraction(number).limit_denominator(24)
    if val == Fraction(0, 1):
        res = ""
    elif val == Fraction(1, 1):
        res = f"{label:}"
    elif val == Fraction(-1, 1):
        res = f"-{label:}"
    elif val.denominator == 1:
        res = f"{val.numerator}{label:}"
    elif val.numerator == 1:
        res = f"{label:}/{val.denominator}"
    else:
        res = f"{val.numerator}{label:}/{val.denominator}"
    return res


def transform_digits_to_string(labels: tuple[str], coefficients, offset: Fraction) -> str:
    """Linear expression as text from the coefficients of the labels and a constant.

    transform_digits_to_string(("x", "y", "z"), (1.0, 0.5, 0.0), 0.6666667)
    gives "x+y/2+2/3" (denominators up to 24).

    Parameters
    ----------
    labels : tuple of str
        Names of the variables, such as ("x", "y", "z") or ("a", "b", "c").
    coefficients : sequence of float or Fraction
        Coefficients in front of the labels.
    offset : float or Fraction
        The constant term.

    Returns
    -------
    str
        The expression; "0" when everything is zero.
    """
    l_res = []
    for _coefficient, _label in zip(coefficients, labels):
        _name = transform_fraction_with_label_to_string(_coefficient, _label)
        if _name == "":
            pass
        elif _name.startswith("-"):
            l_res.append(_name)
        elif l_res == []:
            l_res.append(_name)
        else:
            l_res.append(f"+{_name:}")
    _name = str(Fraction(offset).limit_denominator(24))
    if _name == "0":
        if l_res == []:
            l_res.append(_name)
    elif ((l_res == []) | (_name.startswith("-"))):
        l_res.append(_name)
    else:
        l_res.append(f"+{_name:}")
    return "".join(l_res)


def transform_r_b_to_string(r, b, labels=("x", "y", "z")) -> str:
    """Symmetry operation (rotation matrix r, translation b) as text, such as "x,-y,z+1/2".

    Parameters
    ----------
    r : sequence
        Rotation matrix, rows of coefficients of the labels, shape (3, 3).
    b : sequence
        Translation, three numbers or fractions.
    labels : tuple of str
        Names of the coordinates.

    Returns
    -------
    str
        The three expressions joined by commas.
    """
    l_res = [transform_digits_to_string(labels, _ri, _bi) for _ri, _bi in zip(r, b)]
    return ",".join(l_res)


def split_list_text(value) -> list:
    """Values of a list typed by a user or a model: 'Mn, F', 'Mn and F',
    'Mn F' or ['Mn', 'F'] -> ['Mn', 'F'] (labels have no spaces)."""
    if isinstance(value, (list, tuple)):
        return [str(item).strip() for item in value if str(item).strip()]
    return [item for item in re.split(r"(?:\s*[,;]\s*|\s+and\s+|\s+)", str(value).strip()) if item]


def parse_values_by_label(text, l_label: list) -> dict:
    """{label: value} of 'Mn: Mn3+, F: O2-' (the values of the atoms,
    phases, ... given by their labels); a value without a label ('Mn3+')
    is for every label without its own value. Labels and values have no
    spaces."""
    d_value = {}
    for part in re.split(r"[,;]", str(text)):
        part = part.strip()
        if part == "":
            continue
        match = re.fullmatch(r"(\S+)\s*[:=]\s*(\S+)", part)
        if match is None:
            d_value.update({label: part for label in l_label if label not in d_value})
            continue
        label, value = match.groups()
        if label not in l_label:
            raise ValueError(f"'{part}': no {label} among {', '.join(l_label)}.")
        d_value[label] = value
    return d_value


# Text prefix protocol of CIF 2.0 (also allowed in CIF 1.1 text fields): the
# first line of a ';' text field is a prefix followed by one backslash, and
# every other line of the field starts with that prefix, which is not a part
# of the value. A line of the text then never starts a CIF token (';' that
# ends the field, 'data_', 'loop_', '_tag', '#'), and blank lines and
# indentation survive readers that strip the lines (pycifstar).
TEXT_PREFIX = "> "
_RE_TEXT_PREFIX_HEADER = re.compile(r"^([^\\]+)\\[ \t]*$")


def form_prefixed_text_lines(text: str, prefix: str = TEXT_PREFIX) -> list:
    """Lines of a CIF text field with the text prefix protocol (CIF 2.0).

    Parameters
    ----------
    text : str
        Any text, e.g. Markdown with blank lines, indentation, '#' or ';'
        at the start of a line.
    prefix : str
        The prefix of every line; it has no backslash and does not start
        with ';'.

    Returns
    -------
    list
        The lines between the tag and the end of the field:
        ``[";> \\", "> line 1", ..., ";"]``. ``take_prefixed_text`` of
        the value read back gives the text again, without the spaces at
        the ends of the lines (CIF readers strip them).

    References
    ----------
    CIF 2.0, J. Appl. Cryst. 49, 277-284 (2016), text prefix protocol.
    """
    l_line = [f"{prefix:}{line.rstrip():}".rstrip() for line in str(text).split("\n")]
    return [f";{prefix:}\\"] + l_line + [";"]


def take_prefixed_text(value: str) -> str:
    """Text of the value of a CIF text field written with the text prefix
    protocol (``form_prefixed_text_lines``); a value without the protocol
    is returned as it is, so text fields written by hand are read too.

    The value is the text after the opening ';' as a reader gives it: the
    first line is the prefix and a backslash. A line that is the prefix
    without its trailing spaces (a reader strips them) is a blank line.
    """
    l_line = str(value).split("\n")
    if len(l_line) > 1 and l_line[0].strip() == "":
        l_line = l_line[1:]  # the field was opened by a ';' on its own line
    match = _RE_TEXT_PREFIX_HEADER.match(l_line[0].strip()) if l_line else None
    if match is None:
        return str(value)
    prefix = match.group(1)
    prefix_stripped = prefix.rstrip()
    l_text = []
    for line in l_line[1:]:
        if line.startswith(prefix):
            l_text.append(line[len(prefix):])
        elif line.strip() == prefix_stripped:
            l_text.append("")
        else:  # a line written without the prefix by hand
            l_text.append(line)
    return "\n".join(l_text)


def take_element(type_symbol: str) -> str:
    """Chemical element of a type symbol or an ion: 'Fe3+' -> 'Fe',
    'O2-' -> 'O', '157Gd' -> 'Gd', 'D' -> 'D', 'fe' -> 'Fe', 'Dummy' -> 'Du';
    "" when the symbol has no letter. The isotope numbers are skipped (see
    absorption.take_element_symbol for the isotope itself)."""
    match = re.match(r"\s*\d*([A-Za-z][a-z]?)", str(type_symbol))
    return match.group(1).capitalize() if match else ""


def form_grid_text(column_values, row_values, values) -> str:
    """Text table of the values on a grid of two angles (rcif of 2D powders).

    The first line is the number of rows and the values of the columns,
    every next line the value of a row and the values on it:

        n_row  column_1 column_2 ...
        row_1  value    value    ...

    Parameters
    ----------
    column_values : array-like
        Values of the columns, as gamma or 2theta (degrees), shape (n_column,).
    row_values : array-like
        Values of the rows, as nu or phi (degrees), shape (n_row,).
    values : array-like
        Values on the grid, shape (n_column, n_row): numbers, booleans
        (written True/False) or texts already formatted.

    Returns
    -------
    str
        The table.
    """
    ls_out = [f"{len(row_values):12} " + " ".join(f"{column:6.2f}      " for column in column_values)]
    for i_row, row in enumerate(row_values):
        l_value = [values[i_column][i_row] for i_column in range(len(column_values))]
        ls_out.append(f"{row:12.2f} " + " ".join(
            f"{('True' if value else 'False') if isinstance(value, (bool, numpy.bool_)) else value:12}"
            for value in l_value))
    return "\n".join(ls_out)


def parse_grid_text(text: str, dtype=float) -> tuple:
    """Values of a text table on a grid of two angles (form_grid_text).

    Parameters
    ----------
    text : str
        The table.
    dtype : type
        float, bool (the words True/False) or str (the words as they are).

    Returns
    -------
    tuple
        (column_values, row_values, values): float arrays of shapes
        (n_column,) and (n_row,), and the values of shape (n_column, n_row).
    """
    l_line = text.strip().split("\n")
    column_values = numpy.array(l_line[0].split()[1:], dtype=float)
    l_row, ll_value = [], []
    for line in l_line[1:]:
        l_word = line.split()
        l_row.append(float(l_word[0]))
        ll_value.append(l_word[1:])
    if dtype is bool:
        values = numpy.array([[word == "True" for word in l_word] for l_word in ll_value], dtype=bool)
    else:
        values = numpy.array(ll_value, dtype=dtype)
    return column_values, numpy.array(l_row, dtype=float), values.transpose()
