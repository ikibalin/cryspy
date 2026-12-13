"""All attributes of a CrysPy object addressed by readable paths.

The paths are those of parameters.py (refinable parameters), but every
attribute of every ItemN is reached, also text ones such as
atom_site_susceptibility.chi_type or extinction.model:

    crystal.atom_site_susceptibility[Fe].chi_type
    exp.extinction.model

Only the class definitions (ATTR_NAMES, ATTR_TYPES, D_CONSTRAINTS, ...)
are used, so the objects of new classes derived from DataN, ItemN and
LoopN are reached without any change here.
"""
import re
from collections.abc import Iterator

from cryspy.B_parent_classes.attributes import (
    describe_attributes,
    is_hidden_from_assistant,
    take_allowed_values,
    take_item_class,
    take_item_classes,
    take_visible_items,
)
from cryspy.B_parent_classes.cl_1_item import ItemN
from cryspy.B_parent_classes.cl_2_loop import LoopN
from cryspy.B_parent_classes.cl_3_data import DataN
from cryspy.B_parent_classes.cl_4_global import GlobalN
from cryspy.procedure_assistant.parameters import (
    form_path_aliases,
    form_path_regex,
    remove_labels,
    remove_value_marks,
    split_pattern,
    take_data_name_aliases,
    take_item_label,
)


class AttributeRecord:
    """One attribute of one item: its path and where it is stored."""

    def __init__(self, path: str, item: ItemN, attribute: str):
        self.path = path
        self.item = item
        self.attribute = attribute

    @property
    def value(self):
        if not self.item.is_attribute(self.attribute):
            return None
        return getattr(self.item, self.attribute)

    @property
    def allowed_values(self) -> tuple | None:
        return take_allowed_values(type(self.item), self.attribute)

    @property
    def value_type(self) -> type:
        ind = self.item.ATTR_NAMES.index(self.attribute)
        return self.item.ATTR_TYPES[ind]

    @property
    def flag_constraint(self) -> bool:
        if self.attribute not in self.item.ATTR_REF:
            return False
        return bool(getattr(self.item, f"{self.attribute:}_constraint"))

    def convert_value(self, value):
        """Value of the type of the attribute; an allowed value is found
        ignoring case. Raises ValueError with the explanation."""
        allowed = self.allowed_values
        if allowed is not None:
            value_sh = str(value).strip().strip("'\"").lower()
            for allowed_value in allowed:
                if str(allowed_value).lower() == value_sh:
                    return allowed_value
            s_allowed = ", ".join(str(_) for _ in list(allowed)[:30])
            if len(allowed) > 30:
                s_allowed += ", ..."
            raise ValueError(
                f"'{value:}' is not allowed for {self.path:}; allowed values: {s_allowed:}.")
        value_type = self.value_type
        try:
            if value_type is bool and isinstance(value, str):
                return value.strip().lower() in ("true", "yes", "1")
            return value_type(value)
        except (TypeError, ValueError) as error:
            raise ValueError(
                f"'{value:}' is not {value_type.__name__:} as {self.path:} needs.") from error

    def set_value(self, value):
        setattr(self.item, self.attribute, self.convert_value(value))


def iterate_items(cryspy_object) -> Iterator[tuple[str, ItemN]]:
    """(path, item) of every ItemN of the object, also of the loops:
    'crystal.cell', 'crystal.atom_site[Fe]', ...; not those hidden from
    AI assistants (report_md)."""
    if is_hidden_from_assistant(cryspy_object):
        return
    if isinstance(cryspy_object, GlobalN):
        for obj in cryspy_object.items:
            yield from iterate_items(obj)
    elif isinstance(cryspy_object, DataN):
        data_name = cryspy_object.get_name()
        for block in cryspy_object.items:
            for path, item in iterate_items(block):
                yield f"{data_name:}.{path:}".strip("."), item
    elif isinstance(cryspy_object, LoopN):
        name = cryspy_object.get_name()
        for index, item in enumerate(cryspy_object.items):
            yield f"{name:}[{take_item_label(cryspy_object, item, index):}]", item
    elif isinstance(cryspy_object, ItemN):
        yield cryspy_object.get_name(), cryspy_object


def iterate_blocks(cryspy_object) -> Iterator[tuple[str, object]]:
    """(path, object) of the data blocks, loops and items of the object
    seen by AI assistants."""
    yield from iterate_items(cryspy_object)
    if isinstance(cryspy_object, GlobalN):
        l_obj = take_visible_items(cryspy_object)
    else:
        l_obj = [] if is_hidden_from_assistant(cryspy_object) else [cryspy_object]
    for obj in l_obj:
        if isinstance(obj, DataN):
            yield obj.get_name(), obj
            for block in take_visible_items(obj):
                if isinstance(block, LoopN):
                    yield f"{obj.get_name():}.{block.get_name():}", block
        elif isinstance(obj, LoopN):
            yield obj.get_name(), obj


def take_attribute_records(cryspy_object, flag_defined_only: bool = True
                           ) -> list[AttributeRecord]:
    """All attributes of the object; with flag_defined_only only those
    which have a value."""
    l_record = []
    for path, item in iterate_items(cryspy_object):
        for attribute in item.ATTR_NAMES:
            if flag_defined_only and not item.is_attribute(attribute):
                continue
            l_record.append(AttributeRecord(f"{path:}.{attribute:}", item, attribute))
    return l_record


def find_attribute_records(cryspy_object, pattern: str = "",
                           flag_defined_only: bool = True) -> list[AttributeRecord]:
    """Attributes whose path matches the pattern as in
    find_parameter_records ('chi_type', '*.extinction.model', ...)."""
    l_regex = [form_path_regex(part) for part in split_pattern(pattern)]
    l_record = []
    for record in take_attribute_records(cryspy_object, flag_defined_only):
        path = record.path.lower()
        path_no_label = remove_labels(path)
        if any(regex.search(path) is not None or regex.search(path_no_label) is not None
               for regex in l_regex):
            l_record.append(record)
    return l_record


def take_attribute_record(cryspy_object, path: str,
                          flag_defined_only: bool = False) -> AttributeRecord | None:
    """Attribute with this path; the data block may be given by its data
    name ('exp1.setup.field' for 'diffrn_exp1.setup.field')."""
    path_sh = remove_value_marks(path).strip().lower()
    d_data_name = take_data_name_aliases(cryspy_object)
    for record in take_attribute_records(cryspy_object, flag_defined_only):
        if path_sh in form_path_aliases(record.path, d_data_name):
            return record
    return None


def take_block(cryspy_object, path: str):
    """Data block, loop or item with this path (labels may be left out
    when there is only one such item), or None."""
    path_sh = path.strip().lower()
    # the data block 'crystal_fe' may be called by its data name 'fe'
    d_data_name = take_data_name_aliases(cryspy_object)
    l_match = []
    for block_path, block in iterate_blocks(cryspy_object):
        block_path = block_path.lower()
        l_path = form_path_aliases(block_path, d_data_name)
        if path_sh in l_path:
            return block
        if path_sh in [remove_labels(_) for _ in l_path] + [block_path.split(".", 1)[-1]]:
            l_match.append(block)
    if len(l_match) == 1:
        return l_match[0]
    return None


PATH_RULE = ("A path is lower-case words joined by '_', its parts joined by '.' and the labels "
             "of loop items in []: 'crystal_fe', 'crystal_fe.cell.length_a', "
             "'crystal_fe.atom_site[Fe1].fract_x'. A class name (Crystal, Pd, AtomSiteL) is "
             "never a path.")


def take_assistant_class_names() -> dict[str, type]:
    """{class name: class} of the data blocks, loops and items that AI
    assistants see (all classes derived from DataN, LoopN, ItemN)."""
    d_class, l_new = {}, [DataN, LoopN, ItemN]
    while l_new:
        for sub_class in l_new.pop().__subclasses__():
            if sub_class.__name__ not in d_class and not is_hidden_from_assistant(sub_class):
                d_class[sub_class.__name__] = sub_class
                l_new.append(sub_class)
    return d_class


def explain_class_name(cryspy_object, name: str) -> str:
    """Why a class name ('AtomSiteL', 'Pd') is not taken as a path, with
    the paths of the blocks of this class in the object; empty when the
    name is no class name. A class name is never a path: a path may be
    unique only when one kind of name is a path."""
    name_sh = name.strip()
    # a lower-case name is a path even if a class were named so
    if name_sh == name_sh.lower() or name_sh not in take_assistant_class_names():
        return ""
    l_path = [block_path for block_path, block in iterate_blocks(cryspy_object)
              if type(block).__name__ == name_sh]
    if l_path:
        s_paths = ", ".join(dict.fromkeys(l_path[:10]))
        return f"'{name_sh:}' is a class name, not a path; the paths of its blocks: {s_paths:}."
    return f"'{name_sh:}' is a class name, not a path; the object has no block of this class."


def take_assistant_item_classes() -> list[type[ItemN]]:
    """Classes of the categories that AI assistants see (take_item_classes
    without those hidden from them)."""
    return [item_class for item_class in take_item_classes()
            if not is_hidden_from_assistant(item_class)]


def take_visible_view(cryspy_object):
    """The object as AI assistants see it, to read or print (to_cif):
    a global or data block container without the items hidden from them.
    The view shares the items with the object; changes go to the object
    itself, never through the view (its lists of items are copies)."""
    if not isinstance(cryspy_object, (GlobalN, DataN)):
        return cryspy_object
    # no copy.copy: __getattr__ of the containers is called on an empty object
    view = object.__new__(type(cryspy_object))
    view.__dict__.update(cryspy_object.__dict__)
    view.__dict__["items"] = [take_visible_view(obj) for obj in take_visible_items(cryspy_object)]
    return view


def find_item_classes(name: str) -> list[type[ItemN]]:
    """ItemN classes (also of loops) whose PREFIX or class name is the
    name, or contains it when no name is equal."""
    name_sh = re.sub(r"[\s\-\.]+", "_", name.strip().lower()).strip("_")
    l_class = take_assistant_item_classes()
    l_equal = [item_class for item_class in l_class
               if name_sh in (item_class.PREFIX.lower(), item_class.__name__.lower())]
    if len(l_equal) > 0:
        return l_equal
    return [item_class for item_class in l_class
            if name_sh in item_class.PREFIX.lower() or name_sh in item_class.__name__.lower()]


def explain_allowed_value(word: str) -> str:
    """'X is a value of category.attribute ...' when the word is an allowed
    value of some attribute (e.g. 'gauss' of extinction.model), else ''."""
    word_sh = word.strip().lower()
    if word_sh == "":
        return ""
    l_place = []
    for item_class in take_assistant_item_classes():
        for d_attribute in describe_attributes(item_class):
            allowed = d_attribute["allowed_values"]
            if allowed is None or len(allowed) > 30:
                continue
            if any(str(value).lower() == word_sh for value in allowed):
                l_place.append(
                    f"{item_class.PREFIX:}.{d_attribute['name']:} "
                    f"(allowed: {', '.join(str(_) for _ in allowed):})")
    l_place = list(dict.fromkeys(l_place))
    if len(l_place) == 0:
        return ""
    return (f"'{word:}' is a value of {'; '.join(l_place[:5]):}, not a parameter: "
            "set it with set_attribute.")


def describe_item_class(item_class: type[ItemN]) -> str:
    """Text description of a category: first line of the docstring and the
    attributes with types and allowed values."""
    s_doc = (item_class.__doc__ or "").strip()
    s_doc = s_doc.split("\n\n")[0].replace("\n", " ").strip()
    ls_out = [f"category {item_class.PREFIX:} (class {item_class.__name__:}): {s_doc:}".rstrip(": ")]
    for d_attribute in describe_attributes(item_class):
        l_flag = [d_attribute["type"]]
        if d_attribute["mandatory"]:
            l_flag.append("mandatory")
        if d_attribute["refinable"]:
            l_flag.append("refinable")
        s_line = f"  {d_attribute['cif_tag']:} ({', '.join(l_flag):})"
        allowed = d_attribute["allowed_values"]
        if allowed is not None:
            s_allowed = ", ".join(str(_) for _ in allowed[:30])
            if len(allowed) > 30:
                s_allowed += f", ... ({len(allowed):} values)"
            s_line += f": {s_allowed:}"
        ls_out.append(s_line)
    return "\n".join(ls_out)


def take_object_item_classes(cryspy_object) -> list[type[ItemN]]:
    l_class = []
    for _, block in iterate_blocks(cryspy_object):
        item_class = take_item_class(block)
        if item_class is not None and item_class not in l_class:
            l_class.append(item_class)
    return l_class
