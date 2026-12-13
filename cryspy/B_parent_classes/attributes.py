"""Description of the attributes of ItemN and LoopN classes.

Everything is taken from the class definition (ATTR_NAMES, ATTR_TYPES,
ATTR_CIF, ATTR_REF, D_CONSTRAINTS, PREFIX), so it works for every class
derived from ItemN or LoopN, also for the classes added later:

    >>> import cryspy
    >>> cryspy.take_value_choices(cryspy.AtomSiteSusceptibilityL)
    {'_atom_site_susceptibility_chi_type': ('Ciso', 'Cani')}
    >>> cryspy.next_value_choice(('Ciso', 'Cani'), "ciso")
    'Cani'

Front ends (CrysPy Editor, AI assistants) use these functions instead of
lists of their own.
"""

from cryspy.B_parent_classes.cl_1_item import ItemN

# more allowed values than this are not a choice to switch by a click
# (e.g. the space group names); sets have no order and are no choice either
MAX_VALUE_CHOICES = 12


def take_item_class(obj) -> type | None:
    """Class derived from ItemN of an ItemN or LoopN object or class;
    None when it is not known (e.g. LoopN without ITEM_CLASS)."""
    if isinstance(obj, type):
        if issubclass(obj, ItemN):
            item_class = obj
        else:
            item_class = getattr(obj, "ITEM_CLASS", None)
    elif isinstance(obj, ItemN):
        item_class = type(obj)
    else:  # no getattr: LoopN.__getattr__ recurses without ITEM_CLASS
        item_class = getattr(obj, "__dict__", {}).get(
            "ITEM_CLASS", getattr(type(obj), "ITEM_CLASS", None))
    if not isinstance(item_class, type) or item_class is ItemN:
        return None
    if not isinstance(getattr(item_class, "ATTR_NAMES", None), (tuple, list)):
        return None
    return item_class


def normalize_cif_tag(tag: str) -> str:
    """'_Atom_site_susceptibility.chi_type' -> '_atom_site_susceptibility_chi_type'."""
    return tag.strip().lower().replace(".", "_")


def take_cif_tag(item_class: type, name: str) -> str:
    """Normalized CIF tag of the attribute name of the class."""
    l_name = list(item_class.ATTR_NAMES)
    l_cif = list(getattr(item_class, "ATTR_CIF", l_name))
    name_cif = l_cif[l_name.index(name)] if name in l_name else name
    return normalize_cif_tag(f"_{item_class.PREFIX:}_{name_cif or name:}")


def take_allowed_values(item_class: type, name: str) -> tuple | None:
    """All allowed values of the attribute (D_CONSTRAINTS) or None."""
    d_constraints = getattr(item_class, "D_CONSTRAINTS", {})
    if not isinstance(d_constraints, dict) or name not in d_constraints:
        return None
    return tuple(d_constraints[name])


def take_attribute_choices(item_class: type, name: str) -> tuple | None:
    """Allowed values of a text attribute when they are a short ordered
    list (e.g. chi_type: Ciso, Cani), else None."""
    d_constraints = getattr(item_class, "D_CONSTRAINTS", {})
    if not isinstance(d_constraints, dict):
        return None
    allowed = d_constraints.get(name)
    if not isinstance(allowed, (tuple, list)):
        return None
    if not 1 < len(allowed) <= MAX_VALUE_CHOICES:
        return None
    if not all(isinstance(value, str) for value in allowed):
        return None
    return tuple(allowed)


def take_value_choices(obj) -> dict:
    """Allowed values of the text attributes of an item or a loop, by CIF tag.

    Parameters
    ----------
    obj : ItemN, LoopN or type
        An item or a loop, or its class.

    Returns
    -------
    dict
        Normalized CIF tag -> tuple of the allowed values (a short ordered
        list); empty for an object that is not an item or a loop.
    """
    item_class = take_item_class(obj)
    if item_class is None:
        return {}
    d_choice = {}
    for name in item_class.ATTR_NAMES:
        choices = take_attribute_choices(item_class, name)
        if choices is not None:
            d_choice[take_cif_tag(item_class, name)] = choices
    return d_choice


def take_refinable_cif_tags(obj) -> set:
    """Normalized CIF tags of the refinable attributes (ATTR_REF) of an item or a loop.

    Parameters
    ----------
    obj : ItemN, LoopN or type
        An item or a loop, or its class.

    Returns
    -------
    set of str
        The tags; empty for an object that is not an item or a loop.
    """
    item_class = take_item_class(obj)
    if item_class is None:
        return set()
    attr_ref = getattr(item_class, "ATTR_REF", ())
    if not isinstance(attr_ref, (tuple, list)):  # a property on a class
        return set()
    return {take_cif_tag(item_class, name) for name in item_class.ATTR_NAMES
            if name in attr_ref}


def next_value_choice(choices, value: str) -> str:
    """Value that follows a value in a list of choices, the first after the last.

    The comparison ignores case and quotes.

    Parameters
    ----------
    choices : sequence of str
        The allowed values, in order.
    value : str
        The current value.

    Returns
    -------
    str
        The next value; the first one when value is not in the list.
    """
    l_choice = list(choices)
    value_sh = str(value).strip().strip("'\"").lower()
    for index, choice in enumerate(l_choice):
        if choice.lower() == value_sh:
            return l_choice[(index + 1) % len(l_choice)]
    return l_choice[0]


def describe_attributes(obj) -> list[dict]:
    """Attributes of an item or a loop with their CIF tags, types and allowed values.

    Parameters
    ----------
    obj : ItemN, LoopN or type
        An item or a loop, or its class.

    Returns
    -------
    list of dict
        One dict per attribute with "name", "cif_tag", "type" (name of the
        type), "mandatory", "refinable" and "allowed_values" (a tuple or None;
        a long list or a set is given as it is defined).
    """
    item_class = take_item_class(obj)
    if item_class is None:
        return []
    l_type = list(getattr(item_class, "ATTR_TYPES", ()))
    attr_mandatory = getattr(item_class, "ATTR_MANDATORY_NAMES", ())
    attr_ref = getattr(item_class, "ATTR_REF", ())
    if not isinstance(attr_ref, (tuple, list)):
        attr_ref = ()
    l_description = []
    for index, name in enumerate(item_class.ATTR_NAMES):
        val_type = l_type[index] if index < len(l_type) else str
        allowed = take_allowed_values(item_class, name)
        if allowed is not None and not isinstance(
                item_class.D_CONSTRAINTS[name], (tuple, list)):
            allowed = tuple(sorted(allowed, key=str))
        l_description.append({
            "name": name,
            "cif_tag": take_cif_tag(item_class, name),
            "type": getattr(val_type, "__name__", str(val_type)),
            "mandatory": name in attr_mandatory,
            "refinable": name in attr_ref,
            "allowed_values": allowed})
    return l_description


def take_item_classes() -> list[type]:
    """All classes derived from ItemN that are imported (also those of
    other packages), each once, sorted by PREFIX."""
    l_class, l_new = [], list(ItemN.__subclasses__())
    while len(l_new) > 0:
        item_class = l_new.pop(0)
        if item_class in l_class:
            continue
        l_class.append(item_class)
        l_new.extend(item_class.__subclasses__())
    # the classes of the categories of a read file that CrysPy does not
    # know (make_item_class) are not a part of the library
    l_class = [item_class for item_class in l_class
               if isinstance(getattr(item_class, "PREFIX", None), str)
               and not item_class.__dict__.get("IS_GENERIC", False)]
    return sorted(l_class, key=lambda item_class: item_class.PREFIX)


def is_hidden_from_assistant(obj) -> bool:
    """Whether AI assistants do not see the item or loop (object or
    class): FLAG_HIDDEN_FROM_ASSISTANT of its item class (ReportMd, the
    report of the analysis). Data blocks, unknown categories and other
    objects are seen."""
    item_class = take_item_class(obj)
    return item_class is not None and bool(
        getattr(item_class, "FLAG_HIDDEN_FROM_ASSISTANT", False))


def take_visible_items(container) -> list:
    """Items of a global or data block container that AI assistants see
    (is_hidden_from_assistant)."""
    return [obj for obj in container.items if not is_hidden_from_assistant(obj)]


def take_class_category(obj_class: type) -> str:
    """Name of the category of an ItemN or LoopN class (its PREFIX)."""
    item_class = take_item_class(obj_class)
    prefix = getattr(item_class if item_class is not None else obj_class, "PREFIX", None)
    return prefix if isinstance(prefix, str) else obj_class.__name__


def explain_unknown_data_block(data, l_data_class) -> str:
    """Why a data block of no known type (read as a plain DataN) is none of
    the data classes: the closest class (the fewest categories it does not
    allow, then the fewest it lacks), the mandatory categories it lacks
    and those of the block it does not allow. "" for a block of a known
    class or one that shares no category with any class.

    Parameters
    ----------
    data : DataN
        The data block.
    l_data_class : sequence of type
        The data classes to compare with (cryspy.L_DATA_CLASS).

    Returns
    -------
    str
        "as Pd it lacks setup, phase" ("; Pd has no category X"), or "".
    """
    if type(data).__name__ != "DataN":
        return ""
    s_present = {type(item) for item in data.items}
    l_candidate = []
    for data_class in l_data_class:
        l_lack = [take_class_category(item_class) for item_class in data_class.CLASSES_MANDATORY
                  if item_class not in s_present]
        l_extra = sorted(take_class_category(item_class) for item_class in s_present
                         if item_class not in data_class.CLASSES)
        n_common = len(s_present & set(data_class.CLASSES))
        if n_common > 0:
            l_candidate.append((len(l_extra), len(l_lack), -n_common, data_class.__name__, l_lack, l_extra))
    if not l_candidate:
        return ""
    *_, name, l_lack, l_extra = min(l_candidate)
    ls_out = []
    if l_lack:
        ls_out.append(f"as {name} it lacks {', '.join(l_lack)}")
    if l_extra:
        ls_out.append(f"{name} has no category {', '.join(l_extra)}")
    return "; ".join(ls_out)
