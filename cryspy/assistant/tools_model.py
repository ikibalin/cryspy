"""Assistant tools that read and change the model: attributes, items, atoms and crystals.

They are registered in tools.py (L_ASSISTANT_TOOLS).
"""
import inspect
import re

import numpy

from cryspy.assistant import dependencies, items
from cryspy.assistant.attributes import (
    PATH_RULE,
    describe_item_class,
    explain_allowed_value,
    find_attribute_records,
    find_item_classes,
    iterate_blocks,
    take_attribute_record,
    take_block,
    take_object_item_classes,
    take_visible_view,
)
from cryspy.assistant.procedures import D_BASIC_TYPE
from cryspy.assistant.tool_base import (
    MAX_PARAMETERS_IN_LIST,
    ArgumentsNeeded,
    format_value,
)
from cryspy.cif.base.attributes import is_hidden_from_assistant, take_allowed_values
from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.atom_site import AtomSite
from cryspy.model.crystal import Crystal


def take_data_block(cryspy_object, name: str):
    name_sh = name.strip().lower()
    for item in cryspy_object.items:
        if isinstance(item, DataN):
            if name_sh in (str(item.data_name).lower(), item.get_name()):
                return item
    return None


# rows shown of a loop of a data block whose text is too long (show_model, show_item)
N_ROWS_OF_LONG_LOOP = 10


def form_view_text(cryspy_object, max_length: int) -> str:
    """rcif text of the object, a data block or a category as AI assistants
    see it (take_visible_view), at most max_length characters. When it is
    longer, the loops of the data blocks longer than N_ROWS_OF_LONG_LOOP
    rows (measured points, calculated profile) show their first rows and
    are named first, so that the categories after them (calculated
    reflections) are seen; then the text is cut."""
    view = take_visible_view(cryspy_object)
    text = view.to_cif()
    if len(text) <= max_length:
        return text
    l_path: list = []
    if isinstance(view, (GlobalN, DataN)):
        shorten_long_loops(view, l_path, "" if isinstance(view, GlobalN) else view.get_name())
        text = view.to_cif()
    if l_path:
        text = (f"[loops shown by their first {N_ROWS_OF_LONG_LOOP:} rows: {', '.join(l_path):}; "
                "show_item with the path of a loop shows its rows]\n" + text)
    if len(text) > max_length:
        text = text[:max_length] + "\n[... the rest is cut ...]"
    return text


def shorten_long_loops(view, l_path: list, path: str) -> None:
    """Put in a view of the object or of a data block (take_visible_view:
    its lists of items are copies) views of the first rows of the loops
    longer than N_ROWS_OF_LONG_LOOP rows; 'path (n rows)' of each goes to
    l_path."""
    for index, item in enumerate(view.items):
        path_item = item.get_name() if path == "" else f"{path:}.{item.get_name():}"
        if isinstance(item, (GlobalN, DataN)):
            shorten_long_loops(item, l_path, path_item)
        elif isinstance(item, LoopN) and len(item.items) > N_ROWS_OF_LONG_LOOP:
            loop = object.__new__(type(item))
            loop.__dict__.update(item.__dict__)
            loop.__dict__["items"] = item.items[:N_ROWS_OF_LONG_LOOP]
            view.items[index] = loop
            l_path.append(f"{path_item:} ({len(item.items):} rows)")


def tool_show_model(cryspy_object, block: str = "",
                    max_length: int = 8000) -> str:
    if block.strip() == "":
        return form_view_text(cryspy_object, max_length)
    data = take_data_block(cryspy_object, block)
    if data is None:
        return f"Error: data block '{block:}' is not found."
    return form_view_text(data, max_length)


def tool_list_attributes(cryspy_object, pattern: str = "") -> str:
    l_record = find_attribute_records(cryspy_object, pattern)
    if len(l_record) == 0:
        s_explanation = explain_allowed_value(pattern)
        if s_explanation:
            return f"Error: no attributes match '{pattern:}'. {s_explanation:}"
        return (f"Error: no attributes match '{pattern:}'. Use summarize_object to see "
                "the data blocks and describe_category for the attributes of a category.")
    ls_out = ["path | value | allowed values"]
    for record in l_record[:MAX_PARAMETERS_IN_LIST]:
        allowed = record.allowed_values
        s_allowed = ""
        if allowed is not None and len(allowed) <= 30:
            s_allowed = ", ".join(str(_) for _ in allowed)
        elif allowed is not None:
            s_allowed = f"{len(allowed):} values"
        ls_out.append(f"{record.path:} | {format_value(record.value):} | {s_allowed:}")
    if len(l_record) > MAX_PARAMETERS_IN_LIST:
        ls_out.append(f"... {len(l_record) - MAX_PARAMETERS_IN_LIST:} more, "
                      "give a narrower pattern.")
    return "\n".join(ls_out)


def tool_set_attribute(cryspy_object, path: str, value: str) -> str:
    record = take_attribute_record(cryspy_object, path)
    if record is None:
        l_record = find_attribute_records(cryspy_object, path, flag_defined_only=False)
        if len(l_record) == 1:
            record = l_record[0]
        elif len(l_record) > 1:
            return ("Error: the path is ambiguous, give one of:\n"
                    + "\n".join(record.path for record in l_record[:20]))
        else:
            return (f"Error: no attribute '{path:}'. Use list_attributes to find the path.")
    if record.flag_constraint:
        return f"Error: {record.path:} is constrained by symmetry and cannot be set."
    old_value = record.value
    try:
        record.set_value(value)
    except ValueError as error:
        return f"Error: {error:}"
    return f"{record.path:}: {format_value(old_value):} -> {format_value(record.value):}"


def explain_hidden_item(cryspy_object, path: str) -> str:
    """Error for a path that names an item hidden from AI assistants (the
    report of the analysis): what it is and where the results are; ''
    for any other path."""
    name = path.split(".")[0].strip().lower()
    for item in getattr(cryspy_object, "items", []):
        if is_hidden_from_assistant(item) and str(item.get_name()).lower() == name:
            summary = (inspect.getdoc(type(item)) or "").split("\n")[0].rstrip(".")
            return (f"Error: '{path:}' is not shown: {summary or type(item).__name__} (class "
                    f"{type(item).__name__}), kept by the program and hidden from the assistant, as it records "
                    "the analysis and describes neither the experiments nor the model. The results are in the "
                    "object: list_parameters {\"refined_only\": true} gives the refined parameters, calculate "
                    "the chi_sq of the experiments, diagnose_fit what the fit misses.")
    return ""


def tool_show_item(cryspy_object, path: str, max_length: int = 8000) -> str:
    block = take_block(cryspy_object, path)
    s_value = ""
    if block is None:  # the path of one attribute: its value and its item
        record = take_attribute_record(cryspy_object, path)
        if record is None:
            l_record = find_attribute_records(cryspy_object, path)
            record = l_record[0] if len(l_record) == 1 else None
        if record is None:
            hidden = explain_hidden_item(cryspy_object, path)
            if hidden:
                return hidden
            l_name = [str(data.get_name()) for data in
                      getattr(take_visible_view(cryspy_object), "items", [])]
            # loops of a phase are named after it: 'pd_unpd.pd_peak_nacl', not 'pd_unpd.pd_peak'
            name_block = path.strip().lower().split(".", 1)[0]
            l_category = [block_path for block_path, _ in iterate_blocks(cryspy_object)
                          if block_path.lower().startswith(f"{name_block:}.") and "[" not in block_path]
            s_category = f" The categories of {name_block:}: {', '.join(l_category):}." if l_category else ""
            return (f"Error: '{path:}' is not found.{s_category:} Give the path of a data block, a category, "
                    "an item of a loop or an attribute: 'crystal_fe', 'crystal_fe.cell', "
                    "'crystal_fe.atom_site[Fe]', 'diffrn_exp1.setup.field'. The paths of the data "
                    f"blocks of the object: {', '.join(l_name):}. list_attributes finds the paths "
                    f"of attributes. {PATH_RULE:}")
        block = record.item
        s_value = f"{record.path:} = {format_value(record.value):}\n\n"
    return s_value + form_view_text(block, max_length)


def tool_describe_category(cryspy_object, name: str = "") -> str:
    if name.strip() == "":
        l_class = take_object_item_classes(cryspy_object) if cryspy_object is not None else []
        if len(l_class) == 0:
            return "Error: give the name of a category, e.g. 'cell' or 'atom_site'."
    else:
        l_class = find_item_classes(name)
        if len(l_class) == 0:
            return f"Error: there is no category '{name:}'."
        if len(l_class) > 10:
            return ("Several categories match, give one of: "
                    + ", ".join(item_class.PREFIX for item_class in l_class))
    return "\n\n".join(describe_item_class(item_class) for item_class in l_class)


def tool_add_atom(cryspy_object, crystal: str, label: str, type_symbol: str,
                  fract_x: float, fract_y: float, fract_z: float,
                  occupancy: float = 1., adp_type: str = "",
                  b_iso_or_equiv: float = 0.) -> str:
    data = take_data_block(cryspy_object, crystal)
    if not isinstance(data, Crystal):
        return f"Error: {form_crystal_not_found(cryspy_object, crystal):}"
    atom_site = data.atom_site
    if label in [str(item.label) for item in atom_site.items]:
        return f"Error: atom '{label:}' already exists in '{crystal:}'."
    if adp_type == "":
        # the same kind of isotropic parameter as the other atoms
        l_adp_type = [item.adp_type for item in atom_site.items
                      if item.is_attribute("adp_type")]
        adp_type = "Uiso" if "Uiso" in l_adp_type else "Biso"
    if adp_type not in ("Biso", "Uiso"):
        return ("Error: adp_type should be 'Biso' or 'Uiso'; "
                "anisotropic parameters are set in atom_site_aniso.")
    atom = AtomSite(label=label, type_symbol=type_symbol, fract_x=fract_x,
                    fract_y=fract_y, fract_z=fract_z, occupancy=occupancy,
                    adp_type=adp_type)
    if adp_type == "Biso":
        atom.b_iso_or_equiv = b_iso_or_equiv
    else:
        atom.u_iso_or_equiv = b_iso_or_equiv
    # keep the same columns as the other atoms, so the loop stays printable
    for name in ("b_iso_or_equiv", "u_iso_or_equiv"):
        if not atom.is_attribute(name) and all(
                item.is_attribute(name) for item in atom_site.items):
            setattr(atom, name, 0.)
    atom_site.items.append(atom)
    data.apply_constraints()
    return (f"Atom {label:} ({type_symbol:}) is added to {crystal:} at "
            f"({fract_x:}, {fract_y:}, {fract_z:}).")


def tool_add_item(cryspy_object, category: str, block: str = "",
                  values: dict | None = None, **extra_values) -> str:
    # the values may come as a dict or as separate arguments
    d_value = dict(values or {}, **extra_values)
    try:
        # rows that refer to other rows (one per atom, per phase): added with
        # the rows they need, values found or asked (dependencies.py)
        text = dependencies.add_rows(cryspy_object, category, d_value, block)
        if text is not None:
            return text
        path, container = items.add_item(cryspy_object, category, d_value, block)
    except items.BlockNeeded as error:
        raise ArgumentsNeeded([{
            "name": "block", "type": "string", "enum": list(error.args[0]),
            "question": f"the data block where {category.strip():} is added"}]) from error
    except items.ValuesNeeded as error:
        item_class = items.take_category_class(category)
        l_method = dependencies.find_methods_adding(cryspy_object, item_class.PREFIX)
        if l_method:
            # the rows follow from the object: computed, not asked from the user
            return (f"{item_class.PREFIX:} is computed by {', '.join(l_method):}: call it (call_method or "
                    f"run_procedure) instead of asking the values {', '.join(error.args):}; add_item "
                    "with all of them adds a row by hand.")
        l_missing = []
        for name in error.args:
            d_missing = {"name": name, "question": f"the {name:} of {item_class.PREFIX:}",
                         "type": D_BASIC_TYPE.get(
                             item_class.ATTR_TYPES[item_class.ATTR_NAMES.index(name)], "string")}
            allowed = take_allowed_values(item_class, name)
            if allowed is not None and len(allowed) <= 30:
                d_missing["enum"] = [str(value) for value in allowed]
            l_missing.append(d_missing)
        raise ArgumentsNeeded(l_missing, f"{item_class.PREFIX:} needs these values.") from error
    except ValueError as error:
        return f"Error: {error:}"
    text = container.to_cif()
    if len(text) > 3000:
        text = text[:3000] + "\n[... the rest is cut ...]"
    return f"{path:} is added:\n{text:}"


def tool_remove_item(cryspy_object, path: str) -> str:
    try:
        removed = items.remove_item(cryspy_object, path)
    except ValueError as error:
        return f"Error: {error:}"
    return f"{removed:} is removed."


def take_hkl(h, k, l, hkl: str):
    """numpy array (3, 1) of the indices given as h, k, l or as '5 0 3'."""
    if hkl.strip() != "":
        l_index = re.findall(r"-?\d+(?:\.\d*)?", hkl)
        if len(l_index) != 3:
            raise ValueError(f"hkl '{hkl:}' should have three indices.")
        h, k, l = (float(index) for index in l_index)
    if h is None or k is None or l is None:
        raise ValueError("give the indices h, k, l (or hkl as '5 0 3').")
    return numpy.array([[h], [k], [l]], dtype=float)


def tool_calculate_structure_factor(
        cryspy_object, h: float | None = None, k: float | None = None, l: float | None = None,
        hkl: str = "", crystal: str = "") -> str:
    try:
        index_hkl = take_hkl(h, k, l, hkl)
    except ValueError as error:
        return f"Error: {error:}"
    if crystal.strip() == "":
        l_crystal = [item for item in cryspy_object.items
                     if isinstance(item, Crystal)]
    else:
        l_crystal = [take_data_block(cryspy_object, crystal)]
        if not isinstance(l_crystal[0], Crystal):
            return f"Error: {form_crystal_not_found(cryspy_object, crystal):}"
    if len(l_crystal) == 0:
        return "Error: the object has no crystal."
    s_hkl = " ".join(f"{index:g}" for index in index_hkl[:, 0])
    ls_out = [f"Nuclear structure factor F_N of the reflection ({s_hkl:}), "
              "in 10^-12 cm (per unit cell, with the Debye-Waller factor):"]
    for item in l_crystal:
        f_nucl = complex(numpy.asarray(item.calc_f_nucl(index_hkl)).ravel()[0])
        sthovl = float(numpy.asarray(item.cell.calc_sthovl(
            *index_hkl[:, 0])).ravel()[0])
        ls_out.append(
            f"{item.data_name:}: F_N = {f_nucl.real:.5f} {f_nucl.imag:+.5f}i, "
            f"|F_N| = {abs(f_nucl):.5f}, |F_N|^2 = {abs(f_nucl)**2:.5f}, "
            f"sin(theta)/lambda = {sthovl:.5f} 1/Å")
    return "\n".join(ls_out)


def form_crystal_not_found(cryspy_object, crystal: str) -> str:
    """The error of a crystal name that is not in the object, with the names
    of its crystals (the data names, as 'tbte3', not a space group)."""
    l_name = [str(item.data_name) for item in getattr(cryspy_object, "items", []) if isinstance(item, Crystal)]
    s_name = ", ".join(l_name) if l_name else "none"
    return f"crystal '{crystal:}' is not found; the crystals of the object are: {s_name:}."


def take_named_crystals(cryspy_object, crystal: str = "") -> list:
    """Crystals of the object, or the one named; ValueError if not found."""
    if crystal.strip() == "":
        l_crystal = [item for item in cryspy_object.items if isinstance(item, Crystal)]
        if len(l_crystal) == 0:
            raise ValueError("the object has no crystal.")
        return l_crystal
    item = take_data_block(cryspy_object, crystal)
    if not isinstance(item, Crystal):
        raise ValueError(form_crystal_not_found(cryspy_object, crystal))
    return [item]


def tool_list_atoms_in_unit_cell(cryspy_object, crystal: str = "",
                                 max_atoms: int = 500, atoms: str = "") -> str:
    try:
        l_crystal = take_named_crystals(cryspy_object, crystal)
    except ValueError as error:
        return f"Error: {error:}"
    s_label = {label.lower() for label in re.split(r"[\s,;]+", atoms) if label}
    ls_out = []
    for item in l_crystal:
        d_atom = item.calc_atoms_in_unit_cell()
        l_from = [item.atom_site.items[i_atom].label for i_atom in d_atom["atom_index"]]
        l_kept = [i_out for i_out, label in enumerate(l_from)
                  if not s_label or label.lower() in s_label]
        if s_label and not l_kept:
            ls_out.append(f"Crystal {item.data_name:}: no atoms {atoms:} in atom_site; "
                          "the atoms are " + ", ".join(item.atom_site.label) + ".")
            continue
        moment = d_atom["moment_crystalaxis"]
        n_atom = len(l_kept)
        s_of = f" of {atoms.strip():}" if s_label else ""
        ls_out.append(f"Crystal {item.data_name:}: {n_atom:} atoms{s_of:} in the unit cell "
                      "(generated by the symmetry elements from atom_site).")
        s_head = "| atom | from | x | y | z |"
        s_line = "|---|---|---|---|---|"
        if moment is not None:
            s_head += " M_a, M_b, M_c (μB, along a/|a|, b/|b|, c/|c|) |"
            s_line += "---|"
        ls_out += ["", s_head, s_line]
        for i_out in l_kept[:max_atoms]:
            xyz = d_atom["fract_xyz"][:, i_out]
            line = (f"| {d_atom['label'][i_out]:} | {l_from[i_out]:} | "
                    f"{xyz[0]:.5f} | {xyz[1]:.5f} | {xyz[2]:.5f} |")
            if moment is not None:
                m = moment[:, i_out]
                line += (" |" if numpy.any(numpy.isnan(m)) else
                         " " + ", ".join(f"{v:.4f}" for v in m) + " |")
            ls_out.append(line)
        if n_atom > max_atoms:
            ls_out.append(f"[... {n_atom - max_atoms:} more atoms are cut ...]")
        ls_out.append("")
    return "\n".join(ls_out)


def tool_report_distances_and_angles(cryspy_object, atoms: str = "", crystal: str = "",
                                     max_distance: float = 3., angles: bool = True,
                                     cif: bool = False, hydrogen_bonds: bool = False) -> str:
    try:
        l_crystal = take_named_crystals(cryspy_object, crystal)
        ls_out = []
        for item in l_crystal:
            if len(l_crystal) > 1:
                ls_out.append(f"Crystal {item.data_name:}.")
            if hydrogen_bonds:
                ls_out.append(item.report_hydrogen_bonds())
            else:
                ls_out.append(item.report_distances_and_angles(
                    atoms, max_distance=max_distance, flag_angles=angles, flag_cif=cif))
    except ValueError as error:
        return f"Error: {error:}"
    text = "\n".join(ls_out)
    if len(text) > 6000:
        text = (text[:6000] + "\n[... the rest is cut: give the atoms or a smaller "
                "max_distance ...]")
    return text


def tool_convert_to_p1(cryspy_object, crystal: str = "", name: str = "") -> str:
    try:
        l_crystal = take_named_crystals(cryspy_object, crystal)
    except ValueError as error:
        return f"Error: {error:}"
    if len(l_crystal) > 1:
        return ("Error: the object has several crystals ("
                + ", ".join(item.data_name for item in l_crystal)
                + "); give the crystal to convert.")
    item = l_crystal[0]
    data_name = name.strip() if name.strip() != "" else f"{item.data_name}_p1"
    if take_data_block(cryspy_object, data_name) is not None:
        return f"Error: the data block '{data_name:}' exists already; give another name."
    crystal_p1 = item.to_p1(data_name)
    cryspy_object.add_items([crystal_p1])
    ls_out = [f"Crystal {data_name:} in P1 is added: {len(crystal_p1.atom_site.items):} atoms "
              f"(from {len(item.atom_site.items):} atoms of {item.data_name:})."]
    for loop_name in ("atom_site_aniso", "atom_site_moment", "atom_site_susceptibility",
                      "atom_site_scat"):
        if crystal_p1.is_attribute(loop_name):
            ls_out.append(f"{loop_name:}: {len(getattr(crystal_p1, loop_name).items):} atoms.")
    ls_out.append("Multipoles and local axes are not converted. Experiments still use "
                  f"{item.data_name:}; the new crystal is not in their phases.")
    if item.is_attribute("atom_site_moment_fourier"):
        ls_out.append("The modulated moments (atom_site_moment_Fourier) are not "
                      "converted: the P1 crystal has the nuclear structure only.")
    return "\n".join(ls_out)


def tool_report_ellipsoids(cryspy_object, kind: str = "ADP", crystal: str = "",
                           unit_cell: bool = False, field: float = 1.) -> str:
    try:
        l_crystal = take_named_crystals(cryspy_object, crystal)
        ls_out = []
        for item in l_crystal:
            ls_out.append(f"Crystal {item.data_name:}.")
            ls_out.append(item.report_ellipsoids(kind, flag_unit_cell=unit_cell, field=field))
            ls_out.append("")
    except ValueError as error:
        return f"Error: {error:}"
    return "\n".join(ls_out)


def tool_add_crystal_from_cod(cryspy_object, formula: str = "",
                              cod_id: str = "", name: str = "") -> str:
    from cryspy.io.cod import add_crystal_from_cod
    if formula.strip() == "" and str(cod_id).strip() == "":
        raise ArgumentsNeeded([{
            "name": "formula", "type": "string",
            "question": "the chemical formula of the crystal or its COD number",
            "hint": "e.g. TiO2 or 9008460"}])
    if formula.strip().isdigit() and str(cod_id).strip() == "":  # the COD number as the answer
        formula, cod_id = "", formula.strip()
    try:
        crystal = add_crystal_from_cod(
            cryspy_object, formula=formula, cod_id=str(cod_id),
            data_name=name)
    except ValueError as error:
        return f"Error: {error:}"
    cell = crystal.cell
    return (f"Crystal {crystal.data_name:} is added from COD: space group "
            f"{crystal.space_group.name_hm_alt:}, a, b, c = {cell.length_a:g}, "
            f"{cell.length_b:g}, {cell.length_c:g} Å, "
            f"{len(crystal.atom_site.items):} atoms.")


def form_conversion_warnings(l_warning) -> str:
    """The warnings of a conversion as lines for the answer of a tool."""
    l_message = []
    for warning in l_warning:
        message = str(warning.message)
        if message not in l_message:
            l_message.append(message)
    if len(l_message) == 0:
        return ""
    return "\nNot converted or changed:\n" + "\n".join(f"- {message:}" for message in l_message)


def tool_add_fullprof_files(cryspy_object, file_pcr: str = "", file_data: str = "") -> str:
    import warnings

    from cryspy.io.fullprof import (
        FullProfFormatError,
        add_fullprof_files,
    )
    if file_pcr.strip() == "":
        raise ArgumentsNeeded([{
            "name": "file_pcr", "type": "string",
            "question": "the .pcr file of FullProf", "hint": "e.g. pbso4.pcr"}])
    n_before = len(cryspy_object.items)
    try:
        with warnings.catch_warnings(record=True) as l_warning:
            warnings.simplefilter("always")
            add_fullprof_files(cryspy_object, file_pcr.strip(), file_data=file_data.strip())
    except (FullProfFormatError, ValueError, OSError) as error:
        return f"Error: {error:}"
    l_name = [str(item.data_name) for item in cryspy_object.items[n_before:]]
    return (f"Data blocks {', '.join(l_name):} are added from the FullProf file {file_pcr:}; "
            "refined parameters of FullProf are refined here too."
            + form_conversion_warnings(l_warning))


def tool_save_fullprof_files(cryspy_object, file_pcr: str = "") -> str:
    import warnings

    from cryspy.io.fullprof import save_fullprof_files
    if file_pcr.strip() == "":
        raise ArgumentsNeeded([{
            "name": "file_pcr", "type": "string",
            "question": "the .pcr file to write", "hint": "e.g. fullprof/model.pcr"}])
    try:
        with warnings.catch_warnings(record=True) as l_warning:
            warnings.simplefilter("always")
            l_file = save_fullprof_files(cryspy_object, file_pcr.strip())
    except (ValueError, OSError) as error:
        return f"Error: {error:}"
    return (f"FullProf files are written: {', '.join(l_file):} (and the data files .dat)."
            + form_conversion_warnings(l_warning))
