"""
Input handling
==============

Input routines.


.. versionchanged:: 3.4.0
   Methods to read PROPKA input files (:func:`read_propka` and
   :func:`get_atom_lines_from_input`) have been removed.
"""
from typing import IO, ContextManager, Dict, Iterable, Iterator, Optional, Tuple
import contextlib
import io
import zipfile
from pathlib import Path

import gemmi

from propka.lib import EXPECTED_ATOM_NUMBERS, protein_precheck
from propka.atom import Atom
from propka.conformation_container import ConformationContainer
from propka.molecular_container import MolecularContainer
from propka.output import _PathArg, _PathLikeTypes, _TextIOSource
from propka.parameters import Parameters


def open_file_for_reading(input_file: _TextIOSource) -> ContextManager[IO[str]]:
    """Open file or file-like stream for reading.

    Args:
        input_file: path to file or file-like object. If file-like object,
        then will attempt seek(0).
    """
    if not isinstance(input_file, _PathLikeTypes):
        input_file.seek(0)
        return contextlib.nullcontext(input_file)

    input_file = Path(input_file)

    if not input_file.is_file():
        for p in input_file.parents:
            if not zipfile.is_zipfile(p):
                print(f"Parent {p} is not ZIP file.")
                continue
            # Create a custom context manager that closes both
            # the ZIP file and the stream when the context is exited.
            @contextlib.contextmanager
            def zip_file_reader():
                zf = zipfile.ZipFile(p)
                try:
                    path_string = Path.as_posix(input_file.relative_to(p))
                    stream = zf.open(path_string)
                    wrapped = io.TextIOWrapper(stream)
                    try:
                        yield wrapped
                    finally:
                        wrapped.close()
                        stream.close()
                finally:
                    zf.close()

            return zip_file_reader()

    return contextlib.closing(open(input_file, 'rt'))


def read_molecule_file(
    filename: _PathArg,
    mol_container: MolecularContainer,
    stream: Optional[IO[str]] = None,
) -> MolecularContainer:
    """Read a PDB or mmCIF file into a molecular container.

    Args:
        filename(str):  name of input file. If not using a filestream via the
            ``stream`` argument, should be a path to the file to be read.
        mol_container:  :class:`~propka.molecular_container.MolecularContainer`
            object.
        stream: optional filestream handle. If ``None``, then open
            ``filename`` as a local file for reading.

    Returns:
        updated :class:`~propka.molecular_container.MolecularContainer` object.

    Raises:
        ValueError: if the input type or structure data is invalid.

    Examples:
        There are two main cases for using ``read_molecule_file``. The first
        (and most common) is to pass the input file (``filename``) as a
        string which gives the path of the molecule file to be read (here we
        also pass a :class:`~propka.molecular_container.MolecularContainer`
        object named ``mol_container``).

        >>> read_molecule_file('test.pdb', mol_container)
        <propka.molecular_container.MolecularContainer at 0x7f6e0c8f2310>

        The other use case is when passing a file-like object, e.g. a
        :class:`io.StringIO` class, instance. This is done by passing the
        object via the ``stream`` argument. Since file-like objects do not
        usually have an associated file name, an appropirate file name should
        be passed to the ``filename`` argument. In this case, ``filename`` is
        not opened for reading, but instead is used to help recognise the file
        type (based on a `.pdb`, `.cif`, or `.mmcif` extension) and uses
        ``filename`` to assign a name to the input
        :class:`~propka.molecular_container.MolecularContainer` object.

        >>> read_molecule_file('test.pdb', mol_container,
                               stream=string_io_object)
        <propka.molecular_container.MolecularContainer at 0x7f6e0c8f2310>


    .. versionchanged:: 3.4.0
       PROPKA input files (extension: `.propka_input`) are no longer read.
    """
    input_path = Path(filename)
    mol_container.name = input_path.stem
    input_file_extension = input_path.suffix
    input_file = filename if stream is None else stream

    if input_file_extension.lower() == '.pdb':
        # input is a pdb file. read in atoms and top up containers to make
        # sure that all atoms are present in all conformations
        conformations, conformation_names = read_pdb(
            input_file, mol_container.version.parameters, mol_container)
        if len(conformations) == 0:
            str_ = ('Error: The pdb file does not seem to contain any '
                    'molecular conformations')
            raise ValueError(str_)
        mol_container.conformations = conformations
        mol_container.conformation_names = conformation_names
        mol_container.top_up_conformations()
        # make a structure precheck
        protein_precheck(
            mol_container.conformations, mol_container.conformation_names)
        # set up atom bonding and protonation
        mol_container.version.setup_bonding_and_protonation(mol_container)
        # Extract groups
        mol_container.extract_groups()
        # sort atoms
        for name in mol_container.conformation_names:
            mol_container.conformations[name].sort_atoms()
        # find coupled groups
        mol_container.find_covalently_coupled_groups()
    elif input_file_extension.lower() in ('.cif', '.mmcif'):
        conformations, conformation_names = read_mmcif(
            input_file, mol_container.version.parameters, mol_container)
        if len(conformations) == 0:
            str_ = ('Error: The input file does not seem to contain any '
                    'molecular conformations')
            raise ValueError(str_)
        mol_container.conformations = conformations
        mol_container.conformation_names = conformation_names
        mol_container.top_up_conformations()
        # make a structure precheck
        protein_precheck(
            mol_container.conformations, mol_container.conformation_names)
        # set up atom bonding and protonation
        mol_container.version.setup_bonding_and_protonation(mol_container)
        # Extract groups
        mol_container.extract_groups()
        # sort atoms
        for name in mol_container.conformation_names:
            mol_container.conformations[name].sort_atoms()
        # find coupled groups
        mol_container.find_covalently_coupled_groups()
    else:
        str_ = "Unknown input file type {0!s} for file {1!s}".format(
            input_file_extension, input_path)
        raise ValueError(str_)
    return mol_container


def read_parameter_file(input_file: _PathArg, parameters: Parameters) -> Parameters:
    """Read a parameter file.

    Args:
        input_file:  input file to read
        parameters:  Parameters object
    Returns:
        updated Parameters object
    """
    # try to locate the parameter file
    try:
        ifile = Path(__file__).parent / input_file
        input_ = open_file_for_reading(ifile)
    except (IOError, FileNotFoundError, ValueError, KeyError):
        input_ = open_file_for_reading(input_file)
    with input_ as handle:
        for line in handle:
            parameters.parse_line(line)
    return parameters


def conformation_sorter(conf: str) -> int:
    """TODO - figure out what this function does."""
    model = int(conf[:-1])
    altloc = conf[-1:]
    return model*100+ord(altloc)


def _normalize_altloc(altloc: str) -> str:
    if gemmi.cif.is_null(altloc) or altloc == ' ':
        return 'A'
    if len(altloc) == 1 and altloc in '123456789':
        # Match the existing PDB conversion, e.g. 1 -> A.
        return chr(ord(altloc)+16)
    if len(altloc) == 1 and altloc.isalpha():
        return altloc
    raise ValueError(
        "Invalid mmCIF alternate-location identifier {0!r}; expected a "
        "single letter or digit".format(altloc))


def _normalize_element(element: str) -> str:
    # Normalize element symbols such as c -> C, cl -> Cl, and ZN -> Zn.
    element = element.strip()
    if not element:
        return ''
    return '{0:1s}{1:s}'.format(element[0].upper(), element[1:].lower())


def _get_mmcif_column(table, name: str):
    try:
        column = table.find_column(name)
    except RuntimeError:
        return None
    if len(column) == 0:
        return None
    return column


def _get_mmcif_value(columns, row: int, names, default: str = '') -> str:
    for name in names:
        column = columns.get(name)
        if column is None:
            continue
        value = column[row]
        if not gemmi.cif.is_null(value):
            return gemmi.cif.as_string(value)
    return default


def _get_required_mmcif_value(columns, row: int, names) -> str:
    value = _get_mmcif_value(columns, row, names, '')
    if value == '':
        fields = ', '.join('_atom_site.{0:s}'.format(name) for name in names)
        raise ValueError(
            'Missing required mmCIF atom_site value at row {0:d}: {1:s}'.format(
                row + 1, fields))
    return value


def _get_required_mmcif_int(columns, row: int, names) -> int:
    value = _get_required_mmcif_value(columns, row, names)
    try:
        return int(value)
    except ValueError as err:
        fields = ', '.join('_atom_site.{0:s}'.format(name) for name in names)
        raise ValueError(
            'Invalid integer mmCIF atom_site value at row {0:d}: {1:s}={2!r}'.format(
                row + 1, fields, value)) from err


def _get_required_mmcif_float(columns, row: int, names) -> float:
    value = _get_required_mmcif_value(columns, row, names)
    try:
        return float(value)
    except ValueError as err:
        fields = ', '.join('_atom_site.{0:s}'.format(name) for name in names)
        raise ValueError(
            'Invalid float mmCIF atom_site value at row {0:d}: {1:s}={2!r}'.format(
                row + 1, fields, value)) from err


def _get_optional_mmcif_int(columns, row: int, names, default: int) -> int:
    value = _get_mmcif_value(columns, row, names, '')
    if value == '':
        return default
    try:
        return int(value)
    except ValueError as err:
        fields = ', '.join('_atom_site.{0:s}'.format(name) for name in names)
        raise ValueError(
            'Invalid integer mmCIF atom_site value at row {0:d}: {1:s}={2!r}'.format(
                row + 1, fields, value)) from err


def _make_mmcif_atom(columns, row: int) -> Atom:
    atom = Atom()
    atom_id = _get_required_mmcif_int(columns, row, ['id'])
    res_num = _get_required_mmcif_int(
        columns, row, ['auth_seq_id', 'label_seq_id'])
    atom.set_property(
        numb=atom_id,
        name=_get_required_mmcif_value(
            columns, row, ['auth_atom_id', 'label_atom_id']),
        res_name='{0:<3s}'.format(
            _get_required_mmcif_value(
                columns, row, ['auth_comp_id', 'label_comp_id'])),
        chain_id=_get_required_mmcif_value(
            columns, row, ['auth_asym_id', 'label_asym_id']),
        res_num=res_num,
        icode=_get_mmcif_value(columns, row, ['pdbx_PDB_ins_code'], ' '),
        x=_get_required_mmcif_float(columns, row, ['Cartn_x']),
        y=_get_required_mmcif_float(columns, row, ['Cartn_y']),
        z=_get_required_mmcif_float(columns, row, ['Cartn_z']),
        occ=_get_mmcif_value(columns, row, ['occupancy'], '1.0'),
        beta=_get_mmcif_value(columns, row, ['B_iso_or_equiv'], '0.0'))
    atom.type = _get_required_mmcif_value(
        columns, row, ['group_PDB']).lower()
    if atom.res_name in ['DA ', 'DC ', 'DG ', 'DT ']:
        atom.type = 'hetatm'
    atom.element = _normalize_element(
        _get_required_mmcif_value(columns, row, ['type_symbol']))
    return atom


def _normalize_terminal_oxygen_name(atom: Atom) -> None:
    """Use PDB oxygen names for standard amino acids with CHARMM C termini."""
    if (atom.type == 'atom' and atom.res_name in EXPECTED_ATOM_NUMBERS
            and atom.element == 'O'):
        aliases = {'OT1': 'O', 'OT2': 'OXT'}
        if atom.name in aliases:
            atom.set_property(name=aliases[atom.name])


def get_atom_lines_from_pdb(
    pdb_file: _TextIOSource,
    ignore_residues: Iterable[str] = (),
    keep_protons: bool = False,
    tags: Iterable[str] = ('ATOM  ', 'HETATM'),
    chains: Optional[Iterable[str]] = None,
) -> Iterator[Tuple[str, Atom]]:
    """Get atom lines from PDB file.

    Args:
        pdb_file:  PDB file to parse
        ignore_residues:  list of residues to ignore
        keep_protons:  bool to keep/ignore protons
        tags:  tags of lines that include atoms
        chains:  list of chains
    """
    with open_file_for_reading(pdb_file) as handle:
        lines = handle.readlines()
    nterm_residue = 'next_residue'
    old_residue = None
    terminal = None
    model = 1
    for line in lines:
        tag = line[0:6]
        # set the model number
        if tag == 'MODEL ':
            model = int(line[6:])
            nterm_residue = 'next_residue'
        if tag == 'TER   ':
            nterm_residue = 'next_residue'
        if tag in tags:
            alt_conf_tag = line[16]
            residue_number = line[22: 26]
            # check if we want this residue
            if line[17: 20] in ignore_residues:
                continue
            if chains and line[21] not in chains:
                continue
            # set the Nterm residue number - nessecary because we may need to
            # identify more than one N+ group for structures with alt_conf tags
            if nterm_residue == 'next_residue' and tag == 'ATOM  ':
                # make sure that we reached a new residue - nessecary if OXT is
                # not the last atom inthe previous residue
                if old_residue != residue_number:
                    nterm_residue = residue_number
                    old_residue = None
            # Identify the configuration
            # convert digits to letters
            if alt_conf_tag in '123456789':
                alt_conf_tag = chr(ord(alt_conf_tag)+16)
            if alt_conf_tag == ' ':
                alt_conf_tag = 'A'
            conformation = '{0:d}{1:s}'.format(model, alt_conf_tag)
            atom = Atom(line=line)
            _normalize_terminal_oxygen_name(atom)
            # set the terminal
            if  tag == 'ATOM  ':
                if (atom.name == 'N'
                        and nterm_residue == residue_number):
                    terminal = 'N+'
                if  atom.name in ['OXT', 'O\'\'']:
                    terminal = 'C-'
                    nterm_residue = 'next_residue'
                    old_residue = residue_number
            # and yield the atom
            atom.terminal = terminal
            #ignore hydrogen
            if not (atom.element == 'H' and not keep_protons):
                yield (conformation, atom)
            terminal = None


def read_pdb(pdb_file: _TextIOSource, parameters: Parameters,
             molecule: MolecularContainer):
    """Parse a PDB file.

    Args:
        pdb_file:  file to read
        parameters:  parameters to guide parsing
        molecule:  molecular container
    Returns:
        list with elements:
            1. list of conformations
            2. list of names
    """
    conformations: Dict[str, ConformationContainer] = {}
    # read in all atoms in the file
    lines = get_atom_lines_from_pdb(
        pdb_file, ignore_residues=parameters.ignore_residues,
        keep_protons=molecule.options.keep_protons,
        chains=molecule.options.chains)
    for (name, atom) in lines:
        if name not in conformations.keys():
            conformations[name] = ConformationContainer(
                name=name, parameters=parameters, molecular_container=molecule)
        conformations[name].add_atom(atom)
    # make a sorted list of conformation names
    names = sorted(conformations.keys(), key=conformation_sorter)
    return conformations, names


def read_mmcif(cif_file: _TextIOSource, parameters: Parameters,
               molecule: MolecularContainer):
    """Parse an mmCIF file using gemmi."""
    conformations: Dict[str, ConformationContainer] = {}
    with open_file_for_reading(cif_file) as handle:
        document = gemmi.cif.read_string(handle.read())
    block = document.sole_block()
    table = block.find_mmcif_category('_atom_site.')
    if len(table) == 0:
        return conformations, []

    column_names = [
        'group_PDB', 'id', 'type_symbol', 'auth_atom_id', 'label_atom_id',
        'auth_comp_id', 'label_comp_id', 'auth_asym_id', 'label_asym_id',
        'auth_seq_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'label_alt_id',
        'pdbx_PDB_model_num', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy',
        'B_iso_or_equiv'
    ]
    columns = {name: _get_mmcif_column(table, name) for name in column_names}

    first_residue = {}
    for row in range(len(table)):
        record_type = _get_required_mmcif_value(columns, row, ['group_PDB'])
        if record_type not in ('ATOM', 'HETATM'):
            continue

        atom = _make_mmcif_atom(columns, row)
        _normalize_terminal_oxygen_name(atom)
        if atom.res_name.strip() in parameters.ignore_residues:
            continue
        if molecule.options.chains and atom.chain_id not in molecule.options.chains:
            continue
        if atom.element == 'H' and not molecule.options.keep_protons:
            continue

        alt_conf_tag = _normalize_altloc(
            _get_mmcif_value(columns, row, ['label_alt_id'], 'A'))
        model = _get_optional_mmcif_int(
            columns, row, ['pdbx_PDB_model_num'], 1)
        conformation = '{0:d}{1:s}'.format(model, alt_conf_tag)

        if record_type == 'ATOM':
            chain_key = (model, alt_conf_tag, atom.chain_id)
            if chain_key not in first_residue:
                first_residue[chain_key] = atom.residue_key
            if atom.name == 'N' and first_residue[chain_key] == atom.residue_key:
                atom.terminal = 'N+'
            if atom.name in ['OXT', 'O\'\'']:
                atom.terminal = 'C-'

        if conformation not in conformations:
            conformations[conformation] = ConformationContainer(
                name=conformation, parameters=parameters,
                molecular_container=molecule)
        conformations[conformation].add_atom(atom)

    names = sorted(conformations.keys(), key=conformation_sorter)
    return conformations, names
