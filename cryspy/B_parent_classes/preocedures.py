"""Deprecated: take_items_by_class is in cryspy.B_parent_classes.cl_3_data."""
import warnings

from cryspy.B_parent_classes.cl_3_data import take_items_by_class

__all__ = ["take_items_by_class"]

warnings.warn(
    "cryspy.B_parent_classes.preocedures is deprecated: import take_items_by_class "
    "from cryspy.B_parent_classes.cl_3_data", DeprecationWarning, stacklevel=2)
