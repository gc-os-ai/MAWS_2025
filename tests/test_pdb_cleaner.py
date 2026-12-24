"""
Tests for maws.pdb_cleaner module.

This module tests the PDB parsing and cleaning functions:
- pdb_structure(): Parse single PDB lines
- pdb_reader(): Read and split PDB files
- Various check functions for detecting PDB issues
"""

import logging

import pytest

# Import only the parsing functions that don't require complex dependencies
from maws.pdb_cleaner import (
    _clean_one_file,
    _pad80,
    check_hydrogen,
    pdb_reader,
    pdb_structure,
)


class TestPdbStructure:
    """Tests for pdb_structure() line parser."""

    def test_pdb_structure_parses_atom_line(self):
        """pdb_structure() correctly parses an ATOM record."""
        # Standard ATOM line (columns are fixed-width)
        line = "ATOM      1  N   ALA A   1      10.000  20.000  30.000  1.00 50.00           N"  # noqa: E501
        result = pdb_structure(line)

        # result is a tuple matching PDB_ITEMS
        assert result[0] == "ATOM"  # Records
        assert result[1].strip() == "1"  # AtomSeq
        assert "N" in result[2]  # AtomTyp
        assert result[4].strip() == "ALA"  # ResName
        assert result[5].strip() == "A"  # ChainID

    def test_pdb_structure_parses_hetatm_line(self):
        """pdb_structure() correctly parses a HETATM record."""
        line = "HETATM  500  C1  LIG A 100      15.500  25.500  35.500  1.00 30.00           C"  # noqa: E501
        result = pdb_structure(line)

        assert result[0] == "HETATM"  # Records
        assert result[4].strip() == "LIG"  # ResName

    def test_pdb_structure_handles_short_line(self):
        """pdb_structure() pads short lines to 80 chars."""
        # Short line (less than 80 chars)
        short_line = "ATOM      1  CA  GLY A   1"
        # Should not raise
        result = pdb_structure(short_line)
        assert result[0] == "ATOM"


class TestPad80:
    """Tests for _pad80() helper function."""

    def test_pad80_short_string(self):
        """_pad80() pads short strings to 80 chars."""
        result = _pad80("hello")
        assert len(result) >= 80

    def test_pad80_exact_80_string(self):
        """_pad80() returns 80-char string unchanged."""
        exact_str = "x" * 80
        result = _pad80(exact_str)
        assert len(result) == 80

    def test_pad80_returns_80_chars_for_long_string(self):
        """_pad80() returns at least 80 chars (may truncate or not)."""
        long_str = "x" * 100
        result = _pad80(long_str)
        # The function pads to 80, so result is 80 chars
        assert len(result) >= 80


class TestPdbReader:
    """Tests for pdb_reader() file parser."""

    def test_pdb_reader_returns_tuple(self, sample_pdb_path):
        """pdb_reader() returns (method, main_df, ligand_df) tuple."""
        result = pdb_reader(sample_pdb_path)
        assert len(result) == 3
        method, main_df, ligand_df = result
        # method is a string (may be empty)
        assert isinstance(method, str)
        # main_df is a DataFrame
        assert hasattr(main_df, "columns")

    def test_pdb_reader_parses_atoms(self, sample_pdb_path):
        """pdb_reader() correctly parses ATOM records."""
        _, main_df, _ = pdb_reader(sample_pdb_path)
        # Should have atoms
        assert len(main_df) > 0
        # Should have expected columns
        assert "Records" in main_df.columns
        assert "ResName" in main_df.columns


class TestCheckFunctions:
    """Tests for PDB check/validation functions."""

    def test_check_hydrogen_detects_h(self, sample_pdb_path):
        """check_hydrogen() detects hydrogen atoms if present."""
        _, main_df, _ = pdb_reader(sample_pdb_path)
        result = check_hydrogen(sample_pdb_path, main_df)
        # Result is either None (no H) or filename (has H)
        # We just check it doesn't crash
        assert result is None or isinstance(result, str)


# ---------------------------------------------------------------------------
# Cleaning a file: what reaches tleap must be the structure that was read
# ---------------------------------------------------------------------------


def _atom_line(serial, name, res, chain, seq, alt=" ", element="C", occ=1.00):
    """One ATOM record in the fixed PDB columns."""
    line = (
        "ATOM  "
        f"{serial:>5d}"
        "  "
        f"{name:<3s}"
        f"{alt:1s}"
        f"{res:>3s}"
        " "
        f"{chain:1s}"
        f"{seq:>4d}"
        "    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"{occ:6.2f}{0.0:6.2f}"
        "          "
        f"{element:>2s}"
    )
    assert len(line) == 78, len(line)
    return line + "\n"


def _ter_line(serial, res, chain, seq):
    """One TER record in the fixed PDB columns."""
    return f"TER   {serial:>5d}{'':6s}{res:>3s} {chain:1s}{seq:>4d}\n"


def _records(path):
    """(record name, residue number, atom name) of each line written."""
    out = []
    with open(path) as fr:
        for line in fr:
            if line.startswith(("ATOM", "HETATM", "TER")):
                out.append((line[:6].strip(), line[22:26].strip(), line[12:16].strip()))
    return out


class TestCleanOneFileKeepsTheStructure:
    """_clean_one_file() writes what tleap needs: order, atoms and TER."""

    def test_altloc_does_not_reorder_the_file(self, tmp_path):
        """One altLoc pair must not move any other residue or atom.

        tleap builds connectivity from the order of the file, so a sort that
        is meant only to pick an altLoc must not survive into the output.
        """
        lines, serial = [], 1
        for seq, res in ((8, "ALA"), (9, "GLY"), (10, "SER"), (11, "VAL")):
            for name in ("N", "CA", "C", "O"):
                if res == "SER" and name == "CA":
                    lines.append(
                        _atom_line(serial, name, res, "A", seq, alt="A", occ=0.60)
                    )
                    serial += 1
                    lines.append(
                        _atom_line(serial, name, res, "A", seq, alt="B", occ=0.40)
                    )
                else:
                    lines.append(_atom_line(serial, name, res, "A", seq))
                serial += 1
        lines.append(_ter_line(serial, "VAL", "A", 11))
        source = tmp_path / "altloc.pdb"
        source.write_text("".join(lines))

        written = _records(_clean_one_file(str(source)))

        assert [seq for _, seq, _ in written] == ["8"] * 4 + ["9"] * 4 + ["10"] * 4 + [
            "11"
        ] * 5
        assert [name for _, _, name in written[:4]] == ["N", "CA", "C", "O"]
        assert written[-1][0] == "TER"

    def test_a_chain_after_the_last_ter_is_kept(self, tmp_path):
        """A last chain whose TER is missing is still part of the structure."""
        lines, serial = [], 1
        for name in ("N", "CA", "C", "O"):
            lines.append(_atom_line(serial, name, "ALA", "A", 1))
            serial += 1
        lines.append(_ter_line(serial, "ALA", "A", 1))
        serial += 1
        for name in ("N", "CA", "C", "O"):
            lines.append(_atom_line(serial, name, "GLY", "B", 1))
            serial += 1
        source = tmp_path / "missing_ter.pdb"
        source.write_text("".join(lines))

        out = _clean_one_file(str(source))
        with open(out) as fr:
            chains = {line[21] for line in fr if line.startswith(("ATOM", "HETATM"))}
        assert chains == {"A", "B"}

    def test_cleaning_everything_away_is_an_error(self, tmp_path):
        """An empty cleaned file must not reach tleap unannounced."""
        source = tmp_path / "ligand_only.pdb"
        source.write_text(
            "".join(
                _atom_line(serial, name, "LIG", "A", 1).replace("ATOM  ", "HETATM", 1)
                for serial, name in enumerate(("C1", "C2", "C3"), start=1)
            )
        )
        with pytest.raises(ValueError, match="empty"):
            _clean_one_file(str(source))

    def test_losing_many_atoms_is_reported(self, tmp_path, caplog):
        """Half the atoms dropped is worth a warning, not silence."""
        lines, serial = [], 1
        for name in ("N", "CA", "C", "O"):
            lines.append(_atom_line(serial, name, "ALA", "A", 1))
            serial += 1
        for name in ("C1", "C2", "C3", "C4"):
            lines.append(
                _atom_line(serial, name, "LIG", "A", 2).replace("ATOM  ", "HETATM", 1)
            )
            serial += 1
        source = tmp_path / "half_dropped.pdb"
        source.write_text("".join(lines))

        with caplog.at_level(logging.WARNING):
            _clean_one_file(str(source))
        assert "removed 4 of 8 atoms" in caplog.text

    def test_keeping_one_chain_keeps_the_polymer_not_the_solvent(self, tmp_path):
        """keep="one" must pick the longest polymer chain.

        Waters and ligands are HETATM and routinely outnumber every polymer
        chain, so counting them would keep the solvent and discard the
        protein.
        """
        lines, serial = [], 1
        for seq in (1, 2):
            for name in ("N", "CA", "C", "O"):
                lines.append(_atom_line(serial, name, "ALA", "A", seq))
                serial += 1
        lines.append(_ter_line(serial, "ALA", "A", 2))
        serial += 1
        for seq in range(1, 13):
            lines.append(
                _atom_line(serial, "O", "HOH", "W", seq, element="O").replace(
                    "ATOM  ", "HETATM", 1
                )
            )
            serial += 1
        source = tmp_path / "solvated.pdb"
        source.write_text("".join(lines))

        cleaned = _clean_one_file(str(source), keep="one")
        with open(cleaned) as fr:
            chains = {line[21] for line in fr if line.startswith(("ATOM", "HETATM"))}
        assert chains == {"A"}

    def test_a_water_does_not_displace_a_backbone_atom(self, tmp_path):
        """A HETATM is never an alternative location of an ATOM.

        A water sharing a chain and residue number with a polymer residue
        used to win the altLoc contest on occupancy and then be deleted as a
        non-standard residue, taking the backbone atom with it.
        """
        lines = [
            _atom_line(1, "N", "ALA", "A", 1),
            _atom_line(2, "CA", "ALA", "A", 1),
            _atom_line(3, "C", "ALA", "A", 1),
            _atom_line(4, "O", "ALA", "A", 1, occ=0.50, element="O"),
            _atom_line(5, "CB", "SER", "A", 2, alt="A", occ=0.60),
            _atom_line(6, "CB", "SER", "A", 2, alt="B", occ=0.40),
            _ter_line(7, "SER", "A", 2),
            _atom_line(8, "O", "HOH", "A", 1, element="O").replace(
                "ATOM  ", "HETATM", 1
            ),
        ]
        source = tmp_path / "collide.pdb"
        source.write_text("".join(lines))

        cleaned = _clean_one_file(str(source))
        written = _records(cleaned)
        assert ("ATOM", "1", "O") in written, written

    def test_a_restored_chain_is_terminated(self, tmp_path):
        """A chain restored from after the last TER needs its own TER.

        tleap reads chain breaks from TER records, so a chain left open is
        bonded to whatever precedes it.
        """
        lines = [
            _atom_line(1, "CA", "ALA", "A", 1),
            _ter_line(2, "ALA", "A", 1),
            _atom_line(3, "CA", "GLY", "B", 1),
        ]
        source = tmp_path / "unterminated.pdb"
        source.write_text("".join(lines))

        cleaned = _clean_one_file(str(source))
        assert [rec for rec, _, _ in _records(cleaned)] == [
            "ATOM",
            "TER",
            "ATOM",
            "TER",
        ]

    def test_a_file_with_no_atoms_says_so(self, tmp_path):
        """An empty result is not always cleaning's doing."""
        source = tmp_path / "ligand.pdb"
        source.write_text(
            _atom_line(1, "C1", "LIG", "A", 1).replace("ATOM  ", "HETATM", 1)
        )

        with pytest.raises(ValueError, match="no atoms left to clean"):
            _clean_one_file(str(source), drop_hetatm=True)
