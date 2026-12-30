"""Paths of the refinable parameters and their places in the dictionaries.

A refinable parameter has two addresses:

- its path in the object, readable text used by people, AI assistants, the
  log of the refinement and the labels of the inversed Hessian::

      crystal_fe.cell.length_a
      crystal_fe.atom_site[Fe1].fract_x
      pd_exp.pd_background[3].intensity

  The first part is the data block name, then the item (a row of a loop is
  named in brackets by the value of the key its loop declares, ATTR_INDEX,
  unique in the loop: the label of atom_site, the id of pd_background;
  by its position in a loop without a key), then the attribute name as in
  ATTR_REF;
- its way in the dictionary of the object (``GlobalN.get_dictionary``) used
  by the refinement: ``(block name, key, index)``, e.g.
  ``("crystal_fe", "atom_fract_xyz", (0, 0))``, with the linear map of the
  units ``value_dict = slope * value + offset`` (b_iso = 8 pi^2 u_iso, angles
  in radians).

This module is the one place where the two are connected (take_parameter_entries,
take_dict_paths), so that the refinement, its report and the AI assistant
always name a parameter the same way.
"""
from typing import NamedTuple

import numpy

from cryspy.cif.base.cif_attributes import take_class_or_object_dict
from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN, find_changed_dict_entry
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN


class ParameterRecord:
    """One refinable parameter: its path and where it is stored."""

    def __init__(self, path: str, item: ItemN, attribute: str):
        self.path = path
        self.item = item
        self.attribute = attribute

    @property
    def value(self):
        return getattr(self.item, self.attribute)

    @property
    def sigma(self) -> float:
        return float(getattr(self.item, f"{self.attribute:}_sigma"))

    @property
    def flag_refinement(self) -> bool:
        return bool(getattr(self.item, f"{self.attribute:}_refinement"))

    @property
    def flag_constraint(self) -> bool:
        """True if the parameter is fixed by symmetry or other constraint.

        Items of categories unknown to CrysPy have no constraint flags.
        """
        return bool(getattr(self.item, f"{self.attribute:}_constraint", False))

    def set_refinement(self, flag: bool) -> bool:
        """Switch refinement on or off; constrained parameters stay fixed.

        Returns True if the flag has the requested value afterwards.
        """
        if flag and self.flag_constraint:
            return False
        setattr(self.item, f"{self.attribute:}_refinement", bool(flag))
        return True

    def set_value(self, value: float):
        setattr(self.item, self.attribute, float(value))

    def set_sigma(self, sigma: float):
        setattr(self.item, f"{self.attribute:}_sigma", float(sigma))


class DictEntry(NamedTuple):
    """Place of a parameter in the dictionary of the object."""

    way: tuple  # (block name, key, index)
    slope: float  # value_dict = slope * value + offset
    offset: float


def take_item_label(loop, item: ItemN, index: int) -> str:
    """Label of a row in the paths: the value of the key declared by its
    loop (class or object, ATTR_INDEX, unique in the loop), else the
    position of the row (a loop without a key, a row without its key)."""
    attr_index = loop.ATTR_INDEX
    if attr_index is not None and item.is_attribute(attr_index):
        label = getattr(item, attr_index)
        if label is not None:
            return str(label)
    return str(index)


def form_item_records(item: ItemN, prefix: str, flag_unset: bool = False) -> list[ParameterRecord]:
    """Records of the refinable attributes of an item that have a value
    (flag_unset: of those that have none, optional attributes absent from
    the file)."""
    l_record = []
    for attribute in item.ATTR_REF:
        flag_set = item.is_attribute(attribute) and getattr(item, attribute) is not None
        if flag_set == flag_unset:
            continue
        l_record.append(
            ParameterRecord(f"{prefix:}.{attribute:}", item, attribute))
    return l_record


def form_block_records(block, prefix: str, flag_unset: bool = False) -> list[ParameterRecord]:
    """Records of an item or loop placed in a data block or global
    (flag_unset: see form_item_records)."""
    l_record = []
    if isinstance(block, LoopN):
        name = f"{prefix:}.{block.get_name():}".strip(".")
        for index, item in enumerate(block.items):
            l_record.extend(form_item_records(
                item, f"{name:}[{take_item_label(block, item, index):}]", flag_unset))
    elif isinstance(block, ItemN):
        name = f"{prefix:}.{block.get_name():}".strip(".")
        l_record.extend(form_item_records(block, name, flag_unset))
    return l_record


def take_parameter_records(cryspy_object, flag_unset: bool = False) -> list[ParameterRecord]:
    """All refinable parameters which have a value in the object.

    Parameters
    ----------
    cryspy_object : GlobalN or DataN
        The object.
    flag_unset : bool
        Instead, the refinable attributes without a value (optional ones
        absent from the file, e.g. the strain Y of a phase): a value is
        given to them before they can be refined.
    """
    l_record = []
    if isinstance(cryspy_object, (GlobalN, DataN)):
        if isinstance(cryspy_object, DataN):
            l_data = [cryspy_object]
        else:
            l_data = cryspy_object.items
        for data in l_data:
            if isinstance(data, DataN):
                data_name = data.get_name()
                for block in data.items:
                    l_record.extend(form_block_records(block, data_name, flag_unset))
            else:
                l_record.extend(form_block_records(data, "", flag_unset))
    else:
        l_record.extend(form_block_records(cryspy_object, "", flag_unset))
    return l_record


def is_number(value) -> bool:
    """True for an int or a float (also of numpy), not for a bool.

    Parameters
    ----------
    value : object
        The value.
    """
    return isinstance(value, (int, float, numpy.integer, numpy.floating)) and \
        not isinstance(value, bool)


def take_parameter_entries(cryspy_object, dict_global: dict, l_path=None,
                           flag_only_refined: bool = True) -> dict:
    """Places in the dictionary of the parameters of the object.

    The value of every parameter is changed a little, and the entry of the
    dictionary of its data block that changes with it is its place
    (find_changed_dict_entry); the value is restored afterwards.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals and the experiments.
    dict_global : dict
        Its dictionary (``cryspy_object.get_dictionary()``).
    l_path : collection of str, optional
        Paths of the parameters to look for (default: all parameters).
    flag_only_refined : bool
        Only the refined parameters and their refined entries.

    Returns
    -------
    dict
        Path -> DictEntry(way, slope, offset) of the parameters found.
    """
    d_entry: dict[str, DictEntry] = {}
    if not isinstance(cryspy_object, GlobalN):
        return d_entry
    s_path = None if l_path is None else set(l_path)
    for data in cryspy_object.items:
        if not isinstance(data, DataN) or data.get_name() not in dict_global:
            continue
        data_name = data.get_name()
        for block in data.items:
            for record in form_block_records(block, data_name):
                if s_path is not None and record.path not in s_path:
                    continue
                if flag_only_refined and not record.flag_refinement:
                    continue
                entry = find_record_entry(data, dict_global, record, flag_only_refined)
                if entry is not None:
                    d_entry[record.path] = entry
    return d_entry


def find_record_entry(data: DataN, dict_global: dict, record: ParameterRecord,
                      flag_only_refined: bool = True) -> DictEntry | None:
    """Place in the dictionary of one parameter of a data block.

    Parameters
    ----------
    data : DataN
        The data block of the parameter.
    dict_global : dict
        The dictionary of the object.
    record : ParameterRecord
        The parameter.
    flag_only_refined : bool
        Only the refined entries of the dictionary.

    Returns
    -------
    DictEntry or None
        None when the value is not a number (loops unknown to CrysPy keep
        their values as text) or no entry changes with it.
    """
    data_name = data.get_name()
    if data_name not in dict_global or not is_number(record.value):
        return None
    entry = find_changed_dict_entry(
        data, data_name, dict_global[data_name], record.set_value, record.value,
        flag_only_refined=flag_only_refined)
    return None if entry is None else DictEntry(*entry)


def take_block_parameters_by_paths(data: DataN, ddict: dict, l_parameter_name=None,
                                   l_sigma=None) -> None:
    """Write the refined parameters of a data block back from its dictionary.

    Every refined parameter goes back by its path: its entry in the
    dictionary and the linear map of the units (find_record_entry) give
    ``value = (value_dict - offset) / slope`` and ``sigma = sigma_dict / |slope|``.
    The arrays the data block keeps reduced by symmetry
    (``KEYS_NOT_BY_PATHS``) are left to the block
    (``take_values_not_by_paths``). A dictionary without flags of refinement
    (the calculated data, dict_in_out) has no parameters to write.

    Parameters
    ----------
    data : DataN
        The data block, with the values from which ddict was formed.
    ddict : dict
        The dictionary of the data block after the refinement.
    l_parameter_name : list, optional
        Refined entries of the dictionary, (key, index), in the order of l_sigma.
    l_sigma : list, optional
        Their sigmas in the units of the dictionary.
    """
    if not any(key.startswith("flags_") for key in ddict):
        return
    data_name = data.get_name()
    d_start = {data_name: data.get_dictionary()}
    d_sigma = {}
    for name, sigma in zip(l_parameter_name or [], l_sigma if l_sigma is not None else []):
        d_sigma[(name[0], tuple(int(hh) for hh in numpy.atleast_1d(name[1])))] = float(sigma)
    # all entries are found before a value changes: the object keeps the
    # values of the dictionary d_start while they are looked for
    l_write = []
    for block in data.items:
        for record in form_block_records(block, data_name):
            if not record.flag_refinement or record.flag_constraint:
                continue
            entry = find_record_entry(data, d_start, record)
            if entry is None or entry.way[1] in data.KEYS_NOT_BY_PATHS or entry.way[1] not in ddict:
                continue
            l_write.append((record, entry))
    for record, entry in l_write:
        _, key, index = entry.way
        record.set_value((float(numpy.asarray(ddict[key], dtype=float)[index]) - entry.offset) / entry.slope)
        if (key, index) in d_sigma:
            record.set_sigma(d_sigma[(key, index)] / abs(entry.slope))


def take_dict_paths(cryspy_object, dict_global: dict) -> dict:
    """Paths of the refined parameters by their ways in the dictionary.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals and the experiments.
    dict_global : dict
        Its dictionary (``cryspy_object.get_dictionary()``).

    Returns
    -------
    dict
        Way (block name, key, index) -> path
        ('crystal_fe.atom_site[Fe1].occupancy'), for the refinement log.
    """
    return take_dict_paths_and_bounds(cryspy_object, dict_global)[0]


def take_dict_paths_and_bounds(cryspy_object, dict_global: dict) -> tuple[dict, dict]:
    """Paths and bounds of the refined parameters by their ways in the dictionary.

    The bounds are the limits D_MIN and D_MAX of the items (an extinction
    radius or a mosaicity is not negative), in the units of the dictionary:
    ``bound_dict = slope * bound + offset`` (take_parameter_entries). The
    object clips a value to them when it is written back, so a minimizer
    that steps beyond them would refine what the object cannot keep.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals and the experiments.
    dict_global : dict
        Its dictionary (``cryspy_object.get_dictionary()``).

    Returns
    -------
    tuple of dict
        Way (block name, key, index) -> path, as take_dict_paths, and
        way -> (lower, upper) of the parameters with a limit (-inf or inf
        for the side without one).
    """
    d_path, d_bound = {}, {}
    if not isinstance(cryspy_object, GlobalN):
        return d_path, d_bound
    for data in cryspy_object.items:
        if not isinstance(data, DataN) or data.get_name() not in dict_global:
            continue
        for block in data.items:
            for record in form_block_records(block, data.get_name()):
                if not record.flag_refinement:
                    continue
                entry = find_record_entry(data, dict_global, record)
                if entry is None:
                    continue
                d_path[entry.way] = record.path
                bounds = take_record_bounds(record, entry)
                if bounds is not None:
                    d_bound[entry.way] = bounds
    return d_path, d_bound


def take_record_bounds(record: ParameterRecord, entry: DictEntry) -> tuple | None:
    """(lower, upper) of a parameter in the units of the dictionary, None
    without D_MIN and D_MAX for its attribute."""
    low = take_class_or_object_dict(record.item, "D_MIN").get(record.attribute)
    high = take_class_or_object_dict(record.item, "D_MAX").get(record.attribute)
    if (low is None and high is None) or entry.slope == 0.:
        return None
    # a negative slope swaps the sides; an infinite side stays infinite
    l_bound = [entry.slope * (float(value) if value is not None else sign * numpy.inf) + entry.offset
               for value, sign in ((low, -1.), (high, 1.))]
    return float(min(l_bound)), float(max(l_bound))
