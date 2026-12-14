"""Transform data to objects of cryspy library."""
import logging
import os
import os.path
import re
import sys
import warnings
from importlib import import_module

from pycifstar import Data, Global, Items, Loop, to_global

from cryspy.cif.base.datan import DataN
from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.atom_electron_configuration import (
    AtomElectronConfiguration,
    AtomElectronConfigurationL,
)
from cryspy.cif.categories.atom_local_axes import (
    AtomLocalAxes,
    AtomLocalAxesL,
)
from cryspy.cif.categories.atom_rho_orbital_radial_slater import (
    AtomRhoOrbitalRadialSlater,
    AtomRhoOrbitalRadialSlaterL,
)
from cryspy.cif.categories.atom_site import AtomSite, AtomSiteL
from cryspy.cif.categories.atom_site_aniso import (
    AtomSiteAniso,
    AtomSiteAnisoL,
)
from cryspy.cif.categories.atom_site_crystal_field import AtomSiteCrystalField, AtomSiteCrystalFieldL
from cryspy.cif.categories.atom_site_exchange import (
    AtomSiteExchange,
    AtomSiteExchangeL,
)
from cryspy.cif.categories.atom_site_fourier_wave_vector import (
    AtomSiteFourierWaveVector,
    AtomSiteFourierWaveVectorL,
)
from cryspy.cif.categories.atom_site_g_tensor import (
    AtomSiteGTensor,
    AtomSiteGTensorL,
)
from cryspy.cif.categories.atom_site_moment import (
    AtomSiteMoment,
    AtomSiteMomentL,
)
from cryspy.cif.categories.atom_site_moment_fourier import (
    AtomSiteMomentFourier,
    AtomSiteMomentFourierL,
)
from cryspy.cif.categories.atom_site_moment_table import (
    AtomSiteMomentTable,
    AtomSiteMomentTableL,
    AtomSiteMomentTableScale,
    AtomSiteMomentTableScaleL,
)
from cryspy.cif.categories.atom_site_scat import AtomSiteScat, AtomSiteScatL
from cryspy.cif.categories.atom_site_susceptibility import (
    AtomSiteSusceptibility,
    AtomSiteSusceptibilityL,
)
from cryspy.cif.categories.atom_type import AtomType, AtomTypeL
from cryspy.cif.categories.atom_type_scat import AtomTypeScat, AtomTypeScatL
from cryspy.cif.categories.cell import Cell, CellL
from cryspy.cif.categories.cell_wave_vector import (
    CellWaveVector,
    CellWaveVectorL,
)
from cryspy.cif.categories.channel_ani import ChannelAni, ChannelAniL
from cryspy.cif.categories.channel_col import ChannelCol, ChannelColL
from cryspy.cif.categories.chi2 import Chi2, Chi2L
from cryspy.cif.categories.constraint import Constraint, ConstraintL
from cryspy.cif.categories.density_point import DensityPoint, DensityPointL
from cryspy.cif.categories.diffrn_orient_matrix import (
    DiffrnOrientMatrix,
    DiffrnOrientMatrixL,
)
from cryspy.cif.categories.diffrn_radiation import (
    DiffrnRadiation,
    DiffrnRadiationL,
)
from cryspy.cif.categories.diffrn_refln import DiffrnRefln, DiffrnReflnL
from cryspy.cif.categories.exclude import Exclude, ExcludeL
from cryspy.cif.categories.exptl_absorpt import (
    ExptlAbsorpt,
    ExptlAbsorptL,
    ExptlCrystal,
    ExptlCrystalL,
)
from cryspy.cif.categories.extinction import Extinction, ExtinctionL
from cryspy.cif.categories.field_averaging import FieldAveraging
from cryspy.cif.categories.geom import (
    GeomAngle,
    GeomAngleL,
    GeomBond,
    GeomBondL,
    GeomHbond,
    GeomHbondL,
    GeomTorsion,
    GeomTorsionL,
)
from cryspy.cif.categories.inversed_hessian import InversedHessian
from cryspy.cif.categories.jana_twin import JanaTwin, JanaTwinL
from cryspy.cif.categories.magnetic_broadening import (
    MagneticBroadening,
    MagneticBroadeningL,
)
from cryspy.cif.categories.magnetization_meas import MagnetizationMeas, MagnetizationMeasL
from cryspy.cif.categories.magnetization_powder import MagnetizationPowder
from cryspy.cif.categories.mem_parameters import MEMParameters, MEMParametersL
from cryspy.cif.categories.parent_space_group import ParentSpaceGroup
from cryspy.cif.categories.pd2d_background import Pd2dBackground
from cryspy.cif.categories.pd2d_instr_reflex_asymmetry import (
    Pd2dInstrReflexAsymmetry,
    Pd2dInstrReflexAsymmetryL,
)
from cryspy.cif.categories.pd2d_instr_resolution import (
    Pd2dInstrResolution,
    Pd2dInstrResolutionL,
)
from cryspy.cif.categories.pd2d_meas import Pd2dMeas
from cryspy.cif.categories.pd2d_peak import Pd2dPeak, Pd2dPeakL
from cryspy.cif.categories.pd2d_proc import Pd2dProc
from cryspy.cif.categories.pd_background import PdBackground, PdBackgroundL
from cryspy.cif.categories.pd_instr_axial_divergence import (
    PdInstrAxialDivergence,
)
from cryspy.cif.categories.pd_instr_reflex_asymmetry import (
    PdInstrReflexAsymmetry,
    PdInstrReflexAsymmetryL,
)
from cryspy.cif.categories.pd_instr_resolution import (
    PdInstrResolution,
    PdInstrResolutionL,
)
from cryspy.cif.categories.pd_meas import PdMeas, PdMeasL
from cryspy.cif.categories.pd_peak import PdPeak, PdPeakL
from cryspy.cif.categories.pd_peak_magnetic_k import (
    PdPeakMagneticK,
    PdPeakMagneticKL,
)
from cryspy.cif.categories.pd_proc import PdProc, PdProcL
from cryspy.cif.categories.phase import Phase, PhaseL
from cryspy.cif.categories.range import Range, RangeL
from cryspy.cif.categories.refine_ls import RefineLs, RefineLsL
from cryspy.cif.categories.refln import Refln, ReflnL
from cryspy.cif.categories.refln_susceptibility import (
    ReflnSusceptibility,
    ReflnSusceptibilityL,
)
from cryspy.cif.categories.report_md import ReportMd
from cryspy.cif.categories.restr import (
    RestrAngle,
    RestrAngleL,
    RestrDistance,
    RestrDistanceL,
    RestrTorsion,
    RestrTorsionL,
    RestrWeight,
)
from cryspy.cif.categories.section import Section, SectionL
from cryspy.cif.categories.setup import Setup, SetupL
from cryspy.cif.categories.space_group import SpaceGroup
from cryspy.cif.categories.space_group_symop import (
    SpaceGroupSymop,
    SpaceGroupSymopL,
)
from cryspy.cif.categories.space_group_symop_magn_centering import (
    SpaceGroupSymopMagnCentering,
    SpaceGroupSymopMagnCenteringL,
)
from cryspy.cif.categories.space_group_symop_magn_operation import (
    SpaceGroupSymopMagnOperation,
    SpaceGroupSymopMagnOperationL,
)
from cryspy.cif.categories.space_group_symop_magn_ssg_centering import (
    SpaceGroupSymopMagnSsgCentering,
    SpaceGroupSymopMagnSsgCenteringL,
)
from cryspy.cif.categories.space_group_symop_magn_ssg_operation import (
    SpaceGroupSymopMagnSsgOperation,
    SpaceGroupSymopMagnSsgOperationL,
)
from cryspy.cif.categories.space_group_wyckoff import (
    SpaceGroupWyckoff,
    SpaceGroupWyckoffL,
)
from cryspy.cif.categories.stacking_fault import StackingFault, StackingFaultL
from cryspy.cif.categories.texture import Texture, TextureL
from cryspy.cif.categories.texture_sh import (
    SampleGoniometer,
    TextureSh,
    TextureShCoefficient,
    TextureShCoefficientL,
    TextureShL,
)
from cryspy.cif.categories.tof_background import TOFBackground, TOFBackgroundL
from cryspy.cif.categories.tof_intensity_incident import (
    TOFIntensityIncident,
    TOFIntensityIncidentL,
)
from cryspy.cif.categories.tof_meas import TOFMeas, TOFMeasL
from cryspy.cif.categories.tof_parameters import TOFParameters, TOFParametersL
from cryspy.cif.categories.tof_peak import TOFPeak, TOFPeakL
from cryspy.cif.categories.tof_proc import TOFProc, TOFProcL
from cryspy.cif.categories.tof_profile import TOFProfile, TOFProfileL
from cryspy.exceptions import RcifFileNotFoundError, RcifFormatError
from cryspy.model.crystal import Crystal
from cryspy.model.diffrn import Diffrn
from cryspy.model.magnetization import Magnetization
from cryspy.model.pd import Pd
from cryspy.model.pd2d import Pd2d
from cryspy.model.tof import TOF
from cryspy.numerics.strings import find_prefix

L_ITEM_CLASS = []
L_LOOP_CLASS = []
L_DATA_CLASS = []
L_GLOBAL_CLASS = []
L_FUNCTION_ADD = []


L_ITEM_CLASS.extend([
    AtomElectronConfiguration, AtomLocalAxes, AtomRhoOrbitalRadialSlater,
    AtomSite, AtomSiteAniso, AtomSiteMoment, AtomSiteScat,
    AtomSiteSusceptibility, AtomSiteExchange, AtomSiteGTensor, AtomSiteMomentTable,
    AtomSiteMomentTableScale, AtomSiteCrystalField, AtomType, AtomTypeScat,
    Cell, ChannelAni, ChannelCol, Chi2, Constraint,
    DensityPoint, DiffrnRadiation, DiffrnOrientMatrix, DiffrnRefln,
    Exclude, Extinction, ExptlAbsorpt, ExptlCrystal, MEMParameters, InversedHessian,
    JanaTwin,
    Phase, PdBackground,
    PdInstrAxialDivergence, PdInstrReflexAsymmetry, PdInstrResolution, PdMeas, PdProc, PdPeak,
    Pd2dBackground, Pd2dInstrReflexAsymmetry,
    Pd2dInstrResolution, Pd2dMeas, Pd2dProc, Pd2dPeak,
    Range, RefineLs, Refln, ReflnSusceptibility, ReportMd,
    Section, Setup, SpaceGroupSymopMagnCentering, SpaceGroupSymopMagnOperation,
    SpaceGroup, SpaceGroupSymop, SpaceGroupWyckoff, Texture, TextureSh, TextureShCoefficient,
    SampleGoniometer, TOFBackground,
    TOFIntensityIncident, TOFMeas, MagnetizationMeas, MagnetizationPowder, FieldAveraging,
    TOFParameters, TOFPeak, TOFProc, TOFProfile])


L_ITEM_CLASS.extend([AtomSiteMomentFourier, CellWaveVector, SpaceGroupSymopMagnSsgOperation,
                     SpaceGroupSymopMagnSsgCentering, AtomSiteFourierWaveVector,
                     ParentSpaceGroup])
L_LOOP_CLASS.extend([AtomSiteMomentFourierL, CellWaveVectorL, SpaceGroupSymopMagnSsgOperationL,
                     SpaceGroupSymopMagnSsgCenteringL, AtomSiteFourierWaveVectorL])


L_ITEM_CLASS.extend([MagneticBroadening])
L_LOOP_CLASS.extend([MagneticBroadeningL])


L_ITEM_CLASS.extend([PdPeakMagneticK])
L_LOOP_CLASS.extend([PdPeakMagneticKL])


L_ITEM_CLASS.extend([GeomBond, GeomAngle, GeomTorsion, GeomHbond])
L_LOOP_CLASS.extend([GeomBondL, GeomAngleL, GeomTorsionL, GeomHbondL])


L_ITEM_CLASS.extend([RestrDistance, RestrAngle, RestrTorsion, RestrWeight])
L_LOOP_CLASS.extend([RestrDistanceL, RestrAngleL, RestrTorsionL])


L_ITEM_CLASS.extend([StackingFault])
L_LOOP_CLASS.extend([StackingFaultL])

L_LOOP_CLASS.extend([
    AtomLocalAxesL, AtomElectronConfigurationL, AtomRhoOrbitalRadialSlaterL,
    AtomSiteL, AtomSiteAnisoL, AtomSiteMomentL, AtomSiteScatL,
    AtomSiteSusceptibilityL, AtomSiteExchangeL, AtomSiteGTensorL, AtomSiteMomentTableL,
    AtomSiteMomentTableScaleL, AtomSiteCrystalFieldL, AtomTypeL, AtomTypeScatL,
    CellL, ChannelAniL, ChannelColL, Chi2L, ConstraintL,
    DensityPointL, DiffrnRadiationL, DiffrnOrientMatrixL, DiffrnReflnL,
    ExtinctionL, ExptlAbsorptL, ExptlCrystalL, ExcludeL, MEMParametersL,
    JanaTwinL,
    PhaseL, PdBackgroundL, PdInstrReflexAsymmetryL, PdInstrResolutionL,
    PdMeasL, PdProcL, PdPeakL,
    Pd2dInstrReflexAsymmetryL, Pd2dInstrResolutionL, Pd2dPeakL,
    RangeL, RefineLsL, ReflnL, ReflnSusceptibilityL,
    SectionL, SetupL, SpaceGroupSymopL, SpaceGroupSymopMagnCenteringL,
    SpaceGroupSymopMagnOperationL, SpaceGroupWyckoffL, TextureL, TextureShL, TextureShCoefficientL,
    TOFBackgroundL, TOFIntensityIncidentL, TOFMeasL, MagnetizationMeasL, TOFParametersL, TOFPeakL,
    TOFProcL, TOFProfileL])

L_DATA_CLASS.extend([Crystal, Diffrn, Pd, Pd2d, TOF, Magnetization]) # , MagCrystal

L_GLOBAL_CLASS.extend([])

def take_packages_file() -> str:
    """File with the folders of the user's packages (see add_package).

    It is in the user's folder, as the package folder may be read-only
    (a program built with PyInstaller, a system installation):
    %APPDATA%\\CrysPy\\packages.dat on Windows,
    ~/Library/Application Support/CrysPy/packages.dat on macOS,
    ~/.config/cryspy/packages.dat on Linux ($XDG_CONFIG_HOME is respected).
    The environment variable CRYSPY_PACKAGES_FILE sets another file.
    """
    f_env = os.environ.get("CRYSPY_PACKAGES_FILE", "")
    if f_env != "":
        return f_env
    if sys.platform == "win32":
        dir_base = os.path.join(
            os.environ.get("APPDATA", os.path.expanduser("~")), "CrysPy")
    elif sys.platform == "darwin":
        dir_base = os.path.join(os.path.expanduser("~"), "Library",
                                "Application Support", "CrysPy")
    else:
        dir_base = os.environ.get("XDG_CONFIG_HOME", "")
        if dir_base == "":
            dir_base = os.path.join(os.path.expanduser("~"), ".config")
        dir_base = os.path.join(dir_base, "cryspy")
    return os.path.join(dir_base, "packages.dat")


F_PACKAGES = take_packages_file()
# older versions kept the list in the package folder; it is read
# while the user's file does not exist yet
F_OLD_PACKAGES = os.path.join(os.path.dirname(__file__), "packages.dat")


logger = logging.getLogger(__name__)


def read_package_lines() -> list:
    """Lines of the file of the user's packages (empty if there is none)."""
    for f_name in (F_PACKAGES, F_OLD_PACKAGES):
        if os.path.isfile(f_name):
            with open(f_name) as fid:
                return fid.readlines()
    return []


def write_package_lines(l_line: list):
    """Save the folders of the user's packages; a file that cannot be
    written (read-only folder) is reported, not raised."""
    try:
        dir_name = os.path.dirname(F_PACKAGES)
        if dir_name != "":
            os.makedirs(dir_name, exist_ok=True)
        with open(F_PACKAGES, "w") as fid:
            fid.write("\n".join(l_line) + "\n")
    except OSError as error:
        warnings.warn(f"The list of packages is not saved: {error}",
                      stacklevel=2)


def load_packages():  # noqa: C901, PLR0912
    """Load external packages."""
    l_content = read_package_lines()
    if len(l_content) == 0:
        return
    l_content_new = []
    for f_name in l_content:
        f_name_sh = f_name.strip()
        f_ok = True
        if os.path.isdir(f_name.strip()):
            module_name = os.path.basename(f_name_sh)
            module_way = os.path.dirname(f_name_sh)
            sys.path.append(module_way)
            module = import_module(module_name)
            try:
                for obj in module.CRYSPY_CLASSES:
                    if issubclass(obj, ItemN):
                        if obj not in L_ITEM_CLASS:
                            L_ITEM_CLASS.append(obj)
                    elif issubclass(obj, LoopN):
                        if obj not in L_LOOP_CLASS:
                            L_LOOP_CLASS.append(obj)
                    elif issubclass(obj, DataN):
                        if obj not in L_DATA_CLASS:
                            L_DATA_CLASS.append(obj)
                    elif issubclass(obj, GlobalN):
                        if obj not in L_GLOBAL_CLASS:
                            L_GLOBAL_CLASS.append(obj)
            except AttributeError:
                warnings.warn(f"Module '{module_name:}' in folder: \n {module_way}\n\
does not contains in 'init.py' parameter 'CRYSPY_CLASSES'.", stacklevel=2)
                f_ok = False
            try:
                L_FUNCTION_ADD.extend(module.L_FUNCTION)
            except AttributeError:
                warnings.warn(f"Module '{module_name:}' in folder: \n {module_way}\n\
does not contains in 'init.py' parameter 'L_FUNCTION'.", stacklevel=2)
                f_ok = False
        else:
            f_ok = False
        if f_ok:
            l_content_new.append(f_name_sh)
    # packages that are not found any more are removed from the list
    if l_content_new != [hh.strip() for hh in l_content if hh.strip() != ""]:
        write_package_lines(l_content_new)


def add_package(f_name: str):
    """Add a package of classes and procedures to CrysPy.

    The folder is saved in the list of packages, which CrysPy loads when it is
    imported: the module of the folder gives its classes in CRYSPY_CLASSES and
    its procedures in L_FUNCTION.

    Parameters
    ----------
    f_name : str
        Folder of the package (a Python module).
    """
    l_line = [hh.strip() for hh in read_package_lines() if hh.strip() != ""]
    if f_name.strip() not in l_line:
        l_line.append(f_name.strip())
        write_package_lines(l_line)


def packages():
    """Give list of installed packages."""
    return [hh for hh in read_package_lines() if hh.strip() != ""]


def delete_package(f_name: str):
    """Remove a folder from the list of packages that CrysPy loads.

    Parameters
    ----------
    f_name : str
        Folder of the package, as it was added (add_package).
    """
    f_name_sh = f_name.strip()
    l_line = [hh.strip() for hh in read_package_lines() if hh.strip() != ""]
    if f_name_sh in l_line:
        write_package_lines([hh for hh in l_line if hh != f_name_sh])


def file_to_globaln(file_name: str, item_classes=(), loop_classes=(),
                    data_classes=(), global_classes=()) -> GlobalN:
    """Read a .rcif (CIF) file into a CrysPy object.

    Data blocks are recognised by the classes of CrysPy and the given ones; a
    block that fits none of them becomes a DataN with the items it has. The
    files included by _add_url are read from the folder of the file.

    Parameters
    ----------
    file_name : str
        Name of the file.
    item_classes : sequence of type
        Classes of items (ItemN) to know besides those of CrysPy.
    loop_classes : sequence of type
        Classes of loops (LoopN) to know besides those of CrysPy.
    data_classes : sequence of type
        Classes of data blocks (DataN) to know besides those of CrysPy.
    global_classes : sequence of type
        Classes of global objects (GlobalN) to know besides those of CrysPy.

    Returns
    -------
    GlobalN
        The object.

    Raises
    ------
    RcifFileNotFoundError
        There is no such file.
    RcifFormatError
        The text is not a CIF text.
    """
    if not(os.path.isfile(file_name)):
        raise RcifFileNotFoundError(f"File '{file_name:}' is not found")
    try:
        with open(file_name) as fid:
            s_cont = fid.read()
        if "_add_url" in s_cont:  # the included files are next to file_name
            s_cont = str(to_global(file_name))
    except ValueError as error:
        raise RcifFormatError(f"File '{file_name:}': {error}") from error
    res = str_to_globaln(s_cont, item_classes=item_classes,
                         loop_classes=loop_classes, data_classes=data_classes,
                         global_classes=global_classes)
    return res


def str_to_items(s_cont: str, item_classes=(), loop_classes=()) -> list:
    """Items and loops of a CIF text without data blocks.

    Parameters
    ----------
    s_cont : str
        The CIF text.
    item_classes : sequence of type
        Classes of items (ItemN) to know besides those of CrysPy.
    loop_classes : sequence of type
        Classes of loops (LoopN) to know besides those of CrysPy.

    Returns
    -------
    list
        The items (ItemN) and loops (LoopN).

    Raises
    ------
    RcifFormatError
        The text is not a CIF text.
    """
    data_cif = Data()
    try:
        data_cif.take_from_string(take_modern_space_group_tags(s_cont))
    except ValueError as error:
        raise RcifFormatError(str(error)) from error
    l_item_class = L_ITEM_CLASS + list(item_classes)
    l_loop_class = L_LOOP_CLASS + list(loop_classes)

    l_item = items_to_itemsn(data_cif.items, l_item_class)
    for loop_cif in data_cif.loops:
        l_loop_obj = loop_to_loopn(loop_cif, l_loop_class)
        l_item.extend(l_loop_obj)
    return l_item


# old tags of CIF 1.0 (still in many COD files) -> tags read by CrysPy
D_OLD_SPACE_GROUP_TAGS = {
    "_space_group_name_H-M_alt": ("_symmetry_space_group_name_H-M", ),
    "_space_group_IT_number": ("_symmetry_Int_Tables_number", ),
    "_space_group_name_Hall": ("_symmetry_space_group_name_Hall", ),
}


def take_modern_space_group_tags(cif_text: str) -> str:
    """CIF text where the space group is given by the tags of CrysPy.

    In every data block, an old CIF 1.0 tag (_symmetry_space_group_name_H-M,
    _symmetry_space_group_name_Hall, _symmetry_Int_Tables_number) is copied
    to the new tag when the block has no new one. Without it a block with
    _space_group_IT_number and the old name "B m a b" was read in the
    standard setting "C m c e".
    """
    l_part = re.split(r"(?im)^(?=[ \t]*data_)", cif_text)
    l_part_new = []
    for part in l_part:
        l_line = []
        part_lower = part.lower()
        if not any(old_tag.lower() in part_lower
                   for l_old_tag in D_OLD_SPACE_GROUP_TAGS.values()
                   for old_tag in l_old_tag):
            l_part_new.append(part)  # nothing to copy: no search in long data
            continue
        for tag, l_old_tag in D_OLD_SPACE_GROUP_TAGS.items():
            if re.search(rf"^\s*{re.escape(tag):}\s", part,
                         flags=re.MULTILINE | re.IGNORECASE):
                continue
            for old_tag in l_old_tag:
                match = re.search(rf"^\s*{re.escape(old_tag):}[ \t]+(\S.*?)\s*$",
                                  part, flags=re.MULTILINE | re.IGNORECASE)
                if match is not None:
                    l_line.append(f"{tag:} {match.group(1):}")
                    break
        match = re.match(r"[ \t]*data_\S*[ \t]*\r?\n", part, flags=re.IGNORECASE)
        if len(l_line) != 0 and match is not None:
            part = (part[:match.end()] + "\n".join(l_line) + "\n" +
                    part[match.end():])
        l_part_new.append(part)
    return "".join(l_part_new)


def str_to_globaln(s_cont: str, item_classes=(), loop_classes=(),  # noqa: C901, PLR0912, PLR0915
                   data_classes=(), global_classes=()) -> GlobalN:
    """CrysPy object of a CIF text.

    Data blocks are recognised by the classes of CrysPy and the given ones; a
    block that fits none of them becomes a DataN with the items it has. Old
    CIF 1.0 tags of the space group are read too.

    Parameters
    ----------
    s_cont : str
        The CIF text.
    item_classes : sequence of type
        Classes of items (ItemN) to know besides those of CrysPy.
    loop_classes : sequence of type
        Classes of loops (LoopN) to know besides those of CrysPy.
    data_classes : sequence of type
        Classes of data blocks (DataN) to know besides those of CrysPy.
    global_classes : sequence of type
        Classes of global objects (GlobalN) to know besides those of CrysPy.

    Returns
    -------
    GlobalN
        The object.

    Raises
    ------
    RcifFormatError
        The text is not a CIF text.
    """
    global_cif = Global()
    try:
        global_cif.take_from_string(take_modern_space_group_tags(s_cont))
    except ValueError as error:
        raise RcifFormatError(str(error)) from error
    l_global_item = []
    l_cls_global = []
    l_item_class = L_ITEM_CLASS + list(item_classes)
    l_loop_class = L_LOOP_CLASS + list(loop_classes)
    l_data_class = L_DATA_CLASS + list(data_classes)
    l_global_class = L_GLOBAL_CLASS + list(global_classes)
    if len(global_cif.items)+len(global_cif.loops) > 0:
        l_item_obj = items_to_itemsn(global_cif.items, l_item_class)
        l_global_item.extend(l_item_obj)

        for item in l_item_obj:
            if type(item) not in l_cls_global:
                l_cls_global.append(type(item))

        for loop_cif in global_cif.loops:
            l_loop_obj = loop_to_loopn(loop_cif, l_loop_class)
            l_global_item.extend(l_loop_obj)
            for loop_obj in l_loop_obj:
                if type(loop_obj) not in l_cls_global:
                    l_cls_global.append(type(loop_obj))

    for data_cif in global_cif.datas:
        flag = False

        for cls_data in l_data_class:
            # FIXME: it's bad solution as we loose information which are
            #        not specified as knonw in cryspy library.
            mand_line = cls_data.get_mandatory_attributes(separator="_")
            mand_point = cls_data.get_mandatory_attributes(separator=".")
            l_flag = []
            for m_l, m_p in zip(mand_line, mand_point):
                flag_t = data_cif.is_value(m_l)
                if not(flag_t):
                    flag_t = data_cif.is_value(m_p)
                l_flag.append(flag_t)
            if all(l_flag):
                data_obj = cls_data.from_cif_data(data_cif)
                if data_obj is not None:
                    l_global_item.append(data_obj)
                    if cls_data not in l_cls_global:
                        l_cls_global.append(cls_data)
                    flag = True
        if not(flag):
            l_data_item = []
            l_cls_data = []

            l_item_obj = items_to_itemsn(data_cif.items, l_item_class)
            l_data_item.extend(l_item_obj)
            for item in l_item_obj:
                if type(item) not in l_cls_data:
                    l_cls_data.append(type(item))

            for loop_cif in data_cif.loops:
                l_loop_obj = loop_to_loopn(loop_cif, l_loop_class)
                l_data_item.extend(l_loop_obj)
                for loop_obj in l_loop_obj:
                    if type(loop_obj) not in l_cls_data:
                        l_cls_data.append(type(loop_obj))

            if len(l_data_item) > 0:
                data_obj = items_to_datan(data_cif.name, l_data_item,
                                          l_data_class)
                l_global_item.append(data_obj)


    global_obj = items_to_globaln(global_cif.name, l_global_item,
                                  l_global_class)
    return global_obj


def find_name_prefix(loop_name, l_item_cls):
    """Find name prefix."""
    loop_name = loop_name.strip("_")
    l_loop_prefix = [item_cls.PREFIX for item_cls in l_item_cls]
    l_loop = [loop_prefix for loop_prefix in l_loop_prefix if
              loop_name.startswith(loop_prefix)]
    if len(l_loop) > 0:
        l_loop.sort(key=lambda x: len(x))
        for prefix in l_loop:
            name = loop_name.strip("_")[len(prefix)+1:]
            item_cls = l_item_cls[l_loop_prefix.index(prefix)]
            l_attr_cif = [attr.lower() for attr in item_cls.ATTR_CIF]
            if name.lower() in l_attr_cif:
                separator = loop_name.strip("_")[len(prefix)]
                return prefix, name, separator
    return None, None, None


# TODO: l_item_class should be added as not necessary l_loop_class fully
#       correspond to l_item_class
def loop_to_loopn(loop_cif: Loop, l_loop_class: list) -> LoopN:  # noqa: C901, PLR0912, PLR0915
    """Transform Loop object to ItemN objects."""
    # l_item_class for future.
    l_item_class = []
    l_item_prefix = [item_cls.PREFIX for item_cls in l_item_class]
    l_item_cls_in_def_loop = [loop_cls.ITEM_CLASS for loop_cls in l_loop_class]
    l_loop_prefix = [loop_cls.ITEM_CLASS.PREFIX for loop_cls in l_loop_class]
    l_loop_name = [name.lower() for name in loop_cif.names]
    flag_id = False
    flag_label = False
    flag_type = False
    l_loop_prefix_in = []
    l_loop_name_in = []
    l_loop_separator_in = []

    for loop_name in l_loop_name:
        prefix, name, separator = find_name_prefix(loop_name,
                                                   l_item_cls_in_def_loop)

        if prefix is not None:
            l_name_allowed = [h.lower() for h in l_loop_class[
                l_loop_prefix.index(prefix)].ITEM_CLASS.ATTR_CIF]
            if name.lower() not in l_name_allowed:
                prefix = None
                name = None

        if (prefix is None) | (name is None):
            prefix, name, separator = find_name_prefix(loop_name,
                                                       l_item_cls_in_def_loop)
            if prefix is not None:
                l_name_allowed = [h.lower() for h in l_item_class[
                    l_item_prefix.index(prefix)].ATTR_CIF]
                if name.lower() not in l_name_allowed:
                    prefix = None
                    name = None

        if (prefix is None) | (name is None):
            if loop_name.find(".") != -1:
                prefix, name = loop_name.strip("_").split(".")[:2]
                separator = "."
            else:
                prefix = loop_name.strip("_").split("_")[0]
                name = loop_name.strip("_")[len(prefix)+1:]
                separator = "_"

        if name.lower() == "id":
            flag_id = True
            prefix_id = prefix
            loop_name_id = loop_name

        if name.lower() == "label":
            flag_label = True
            prefix_label = prefix
            loop_name_label = loop_name

        if name.lower() == "type":
            flag_type = True
            prefix_type = prefix
            loop_name_type = loop_name

        l_loop_prefix_in.append(prefix)
        l_loop_name_in.append(name)
        l_loop_separator_in.append(separator)


    # in the order of the file: the same file is written the same way
    l_loopn = []
    for prefix in dict.fromkeys(l_loop_prefix_in):
        loop_cls = LoopN
        if prefix in l_loop_prefix:
            loop_cls = l_loop_class[l_loop_prefix.index(prefix)]

        l_loop_name_cif = []
        ll_val_cif = []
        separator = "_"
        for loop_name, prefix_in, _name_in, separator_in in zip(
                l_loop_name, l_loop_prefix_in, l_loop_name_in,
                l_loop_separator_in):
            if prefix == prefix_in:
                l_loop_name_cif.append(loop_name)
                ll_val_cif.append(loop_cif[loop_name])
                separator = separator_in
        if flag_id:
            if prefix_id != prefix:
                loop_new_name_id = "_"+prefix+f"{separator:}id"
                l_loop_name_cif.append(loop_new_name_id)
                ll_val_cif.append(loop_cif[loop_name_id])
        elif flag_label:
            if prefix_label != prefix:
                loop_new_name_label = "_"+prefix+f"{separator:}label"
                l_loop_name_cif.append(loop_new_name_label)
                ll_val_cif.append(loop_cif[loop_name_label])
        elif flag_type:
            if prefix_type != prefix:
                loop_new_name_type = "_"+prefix+f"{separator:}type"
                l_loop_name_cif.append(loop_new_name_type)
                ll_val_cif.append(loop_cif[loop_name_type])
        ll_val_cif_t = [[ll_val_cif[i_2][i_1] for i_2 in range(len(
            ll_val_cif))] for i_1 in range(len(ll_val_cif[0]))]
        obj = Data(loops=[Loop(names=l_loop_name_cif, values=ll_val_cif_t,
                               name=loop_cif.name)])
        loopn = loop_cls.from_cif_data(obj)

        if loopn is None:
            loop_cls = LoopN
            loopn = loop_cls.from_cif_data(obj)
        if loopn is not None:
            l_loopn.append(loopn)
        else:
            logger.debug("l_loop_name_cif: %s", l_loop_name_cif)
    return l_loopn


def items_to_itemsn(items_cif: Items, l_item_class: list) -> list[ItemN]:
    """Transform Items object to items of ItemN classes."""

    l_item = []
    l_name_cif = list(items_cif.names)
    flag_point_separator = all([name.find(".") == -1
                                for name in l_name_cif])
    if flag_point_separator:
        separator = "_"
    else:
        separator = "."

    for cls_item in l_item_class:
        prefix = cls_item.PREFIX

        separator_loc = "_"

        l_cls_mand_cif = [f"_{prefix:}{separator_loc:}{attr_cif:}"
                          for attr_cif in cls_item.ATTR_MANDATORY_CIF]

        l_cls_all_cif = [f"_{prefix:}{separator_loc:}{attr_cif:}"
                         for attr_cif in (cls_item.ATTR_MANDATORY_CIF +
                                          cls_item.ATTR_OPTIONAL_CIF)]

        flag_mand = all([items_cif.is_value(name) for name in l_cls_mand_cif])
        flag_any = any([items_cif.is_value(name) for name in l_cls_all_cif])

        if not(flag_any):
            separator_loc = "."
            l_cls_mand_cif = [f"_{prefix:}{separator_loc:}{attr_cif:}"
                              for attr_cif in cls_item.ATTR_MANDATORY_CIF]

            l_cls_all_cif = [f"_{prefix:}{separator_loc:}{attr_cif:}"
                             for attr_cif in (cls_item.ATTR_MANDATORY_CIF +
                                              cls_item.ATTR_OPTIONAL_CIF)]

            flag_mand = all([items_cif.is_value(name) for name in
                             l_cls_mand_cif])
            flag_any = any([items_cif.is_value(name) for name in
                            l_cls_all_cif])

        item_obj = None
        if flag_mand:
            items_small = items_cif.items_with_prefix(f"_{prefix:}")
            item_obj = cls_item.from_cif_data(Data(items=items_small))
        elif flag_any:
            items_small = items_cif.items_with_prefix(f"_{prefix:}")
            item_obj = ItemN.from_cif_data(Data(items=items_small))

        if item_obj is not None:
            l_item.append(item_obj)
            l_name_cif_remove = [name.lower() for name in l_cls_all_cif
                                 if bool(l_name_cif.count(name.lower()))]
            for name in l_name_cif_remove:
                l_name_cif.remove(name)

    if len(l_name_cif) != 0:
        if separator == ".":
            l_prefix_cif = [(name[1:]).split(separator)[0]
                            for name in l_name_cif]
        else:
            l_prefix_cif = find_prefixes(l_name_cif)

        for prefix in l_prefix_cif:
            names = [name_cif for name_cif in l_name_cif if
                     name_cif.startswith("_"+prefix)]
            items_small = items_cif.items_with_names(names)
            item_obj = ItemN.from_cif_data(Data(items=items_small))
            l_item.append(item_obj)
    return l_item


def find_prefixes(l_name_cif):
    """Find prefix."""
    # in the order of the file: the same file is written the same way
    l_short_prefix_cif = list(dict.fromkeys([(name[1:]).split("_")[0]
                                             for name in l_name_cif]))
    l_prefix_cif = []
    for short_prefix_cif in l_short_prefix_cif:
        l_name_2_cif = [name for name in l_name_cif
                        if (name[1:]).split("_")[0] == short_prefix_cif]
        prefix_cif = find_prefix(*tuple(l_name_2_cif))
        l_prefix_cif.append(prefix_cif[1:])
    return l_prefix_cif


def items_to_globaln(global_name: str, items: list, l_global_class):
    """
    Items to suitable GlobalN class.

    Parameters
    ----------
    global_name : str
        name of the GlobalN.
    items : List[Union[ItemN, LoopN, DataN]]
        List of items.
    l_global_class : list
        List of GlobalN classes to choose one of them.

    Returns
    -------
    global_obj : TYPE
        Object of GlobalN class or one of l_global_classes.

    """
    global_obj = None
    classes = set([type(item) for item in items])
    l_global_class  = []
    for cls_global in l_global_class:
        flag_mand = all([cls_mand in classes
                         for cls_mand in cls_global.CLASSES_MANDATORY])
        flag_opt = all([class_ in cls_global.CLASSES
                        for class_ in classes])
        if (flag_mand & flag_opt):
            global_obj = cls_global()
            global_obj.global_name = global_name
            global_obj.add_items(items)

    if global_obj is None:
        global_obj = GlobalN.make_container((), tuple(classes), "global")
        global_obj.global_name = global_name
        global_obj.add_items(items)
    return global_obj


def items_to_datan(data_name: str, items: list, l_data_class):
    """
    Items to suitable GlobalN class.

    Parameters
    ----------
    data_name : str
        name of the DataN.
    items : List[Union[ItemN, LoopN]]
        List of items.
    l_data_class : list
        List of DataN classes to choose one of them.

    Returns
    -------
    data_obj : TYPE
        Object of DataN class or one of l_data_classes.

    """
    data_obj = None
    classes = set([type(item) for item in items])
    for cls_data in l_data_class:
        flag_mand = all([cls_mand in classes
                         for cls_mand in cls_data.CLASSES_MANDATORY])
        flag_opt = all([class_ in cls_data.CLASSES
                        for class_ in classes])

        if (flag_mand & flag_opt):
            data_obj = cls_data()
            data_obj.data_name = data_name
            data_obj.add_items(items)

    if data_obj is None:
        data_obj = DataN.make_container((), tuple(classes), "data")
        data_obj.data_name = data_name
        data_obj.add_items(items)
    return data_obj
