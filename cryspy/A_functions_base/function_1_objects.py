"""Module realized some operations with python objects

"""
from types import FunctionType


def get_functions_of_objet(obj):
    """Public methods of the class of an object, with their arguments, as text.

    Parameters
    ----------
    obj : object
        Any object; the functions defined in its own class (not inherited)
        whose names do not start with "_" are listed.

    Returns
    -------
    list of str
        Sorted texts "method(argument_1, argument_2)", without self.
    """
    ls_out = []
    l_method = [_1 for _1, _2 in type(obj).__dict__.items()
                if ((type(_2) is FunctionType) &
                    (not(_1.startswith("_"))))]
    for method in l_method:
        func = getattr(obj, method)
        l_param = [_ for _ in
                   func.__code__.co_varnames[:func.__code__.co_argcount]
                   if _ != "self"]
        s_par = ""
        if len(l_param) > 0:
            s_par = ", ".join(l_param)
        s_val = f"{method:}({s_par:})"
        ls_out.append(s_val)
    return sorted(ls_out)


def variable_name_to_string(variable_name: tuple, flag_html: bool = True):
    """Text of the name of a refined variable, such as ".cell.length_a".

    Parameters
    ----------
    variable_name : tuple
        Name of the variable ((name, value), (name, value), ...): the first
        pair (the object) is skipped; a pair with an integer value is written
        name[value], with an empty value name, otherwise name_value.
    flag_html : bool
        Write the last part in bold (<b>...</b>).

    Returns
    -------
    str
        The parts joined by ".", starting with ".".
    """
    ls_out = []
    for name_val in variable_name[1:]:
        name, val = name_val
        if ((val is None) | (val == "")):
            ls_out.append(f"{name_val[0]:}")
        elif isinstance(name_val[1], int):
            ls_out.append(f"{name_val[0]:}[{name_val[1]:}]")
        else:
            ls_out.append(f"{name_val[0]:}_{name_val[1]:}")
    if flag_html:
        ls_out[-1] = "<b>"+ls_out[-1]+"</b>"
    return '.'+'.'.join(ls_out)


def change_variable_name(variable_name: tuple, ending: str = ""):
    """Name of a variable with a suffix added to its last part.

    change_variable_name(name, "sigma") gives the name of the sigma of the
    variable: (..., ("length_a", )) becomes (..., ("length_a_sigma", )).

    Parameters
    ----------
    variable_name : tuple
        Name of the variable ((name, value), (name, value), ...).
    ending : str
        Suffix added to the last name after "_"; the name is returned
        unchanged when it is empty.

    Returns
    -------
    tuple
        The modified name.
    """
    if ending == "":
        res = variable_name
    elif len(variable_name[-1]) == 1:
        res = variable_name[:-1] + ((f"{variable_name[-1][0]:}_{ending:}", ), )
    else:
        res = variable_name[:-1] + ((f"{variable_name[-1][0]:}_{ending:}",
                                     variable_name[-1][1]), )
    return res


def get_table_html_for_variables(obj):
    """HTML table of the refined variables of an object with their values and sigmas.

    Parameters
    ----------
    obj : ItemN, LoopN or GlobalN
        Object with the methods get_variable_names and get_variable_by_name.

    Returns
    -------
    str
        The table <table>...</table>; with only the frame when the object has
        no refined variables.
    """
    ls_html=["<table border='1'>"]
    variable_names = obj.get_variable_names()
    ls_variables = []
    if len(variable_names) != 0:
        ls_variables.append("<th>Variable</th><th>Value</th><th>Sigma</th>")
        ls_variables.extend([f"<td>{variable_name_to_string(var_name):} </td> \
<td>{obj.get_variable_by_name(var_name):}</td>\
<td>{obj.get_variable_by_name(change_variable_name(var_name, 'sigma')):}</td>"
for var_name in variable_names])

    for variables in ls_variables:
        ls_html.append(f"<tr>{variables}</tr>")
    ls_html.append("</table>")

    return " ".join(ls_html)


def form_items_by_dictionary(item_class, d_items):
    """
    Form items for loop when variables are given by dictionary
    """
    items = []
    if "items" in d_items.items():
        items  = d_items["items"]
    elif len(d_items.items()) > 0:
        i=0
        for hh in zip(*d_items.items()):
            if i==0:
                keys = hh
                i += 1
            else:
                vals = hh

        for val in zip(*vals):
            d_item = {}
            for k,v in zip(keys, val):
                d_item[k]=v
            item = item_class(**d_item)
            items.append(item)

    return items
