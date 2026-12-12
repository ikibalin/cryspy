"""ReportMd class: the report of the analysis in Markdown (_report_md)."""
from typing import NoReturn

from cryspy.A_functions_base.function_1_strings import (
    form_prefixed_text_lines,
    take_prefixed_text,
)
from cryspy.B_parent_classes.cl_1_item import ItemN


class ReportMd(ItemN):
    """Report of the analysis of the file in Markdown.

    A growing report kept in the rcif file: the checks, actions,
    parameters, results, interpretation, uncertainties and next steps of
    the analysis (the AI assistant of CrysPy Editor writes it in the mode
    R@R). It is an item of the whole object (after ``global_``); the
    Markdown is the content, the View tab shows it as html. Images are
    Markdown images, best as ``data:image/png;base64,...`` so that the
    file keeps them.

    The text is written as a text field with the text prefix protocol of
    CIF 2.0 (every line after ``> ``), so that blank lines, indentation
    and lines starting with ``#``, ``;`` or ``data_`` are kept. Spaces at
    the end of a line are not kept (CIF readers strip them): the Markdown
    hard line break of two trailing spaces is lost. The View tab does
    not need it: every line of a paragraph stays a line there
    (``md_to_html``).

    Every image in base64 adds 20-60 kB to the file (a PNG of a figure at
    72 dpi); CrysPy Editor keeps the images of the last session of R@R
    only, so the report takes at most a few hundred kB of the file.

    Attributes
    ----------
        - md
    """

    ATTR_MANDATORY_NAMES = ("md", )
    ATTR_MANDATORY_TYPES = (str, )
    ATTR_MANDATORY_CIF = ("md", )

    ATTR_OPTIONAL_NAMES = ()
    ATTR_OPTIONAL_TYPES = ()
    ATTR_OPTIONAL_CIF = ()

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    ATTR_REF = ()
    ATTR_SIGMA = ()
    ATTR_CONSTR_FLAG = ()
    ATTR_REF_FLAG = ()
    ATTR_CONSTR_MARK = ()

    D_CONSTRAINTS = {}
    D_DEFAULT = {}

    PREFIX = "report"

    # notes of the analysis, not the experiment or the model: the AI
    # assistant does not read its old conclusions as facts of the data
    FLAG_HIDDEN_FROM_ASSISTANT = True

    def __init__(self, **kwargs) -> NoReturn:
        super().__init__()
        self.__dict__["D_MIN"] = {}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def get_name(self) -> str:
        """Name of the item in the object (``obj.report_md``): the prefix
        'report' is taken by the method report() of the objects."""
        return "report_md"

    @classmethod
    def from_cif_data(cls, cif_data):
        """Object from CIF data read by pycifstar; the text prefix of the
        lines (``to_cif``) is removed."""
        item = super().from_cif_data(cif_data)
        if item is not None and item.is_attribute("md") and item.md is not None:
            item.md = take_prefixed_text(item.md)
        return item

    def to_cif(self, separator: str = "_", flag_all_attributes: bool = False) -> str:
        """The item in rcif format: the Markdown in a text field with the
        text prefix protocol of CIF 2.0."""
        text = self.md if self.is_attribute("md") and self.md is not None else None
        if text is None:
            return f"_{self.PREFIX:}{separator:}md ." if flag_all_attributes else ""
        return "\n".join([f"_{self.PREFIX:}{separator:}md"] + form_prefixed_text_lines(text))

    def report(self) -> str:
        """The Markdown of the report (shown as html in the View tab)."""
        if not self.is_attribute("md") or self.md is None:
            return ""
        return str(self.md)
