"""Catalog lookup retains strict ID and coordinate matching at cohort scale."""

import pytest

import validate_inputs


def locus(name, start=100, motif="CAG", **aliases):
    return {"locus_id": name, "chr": "chr1", "start": str(start),
            "end": str(start + 30), "primary_motif": motif, **aliases}


def records(tmp_path, rows, caller, line):
    catalog = tmp_path / f"{caller}.bed"
    catalog.write_text(line + "\n")
    return validate_inputs.catalog_records(caller, catalog, {row["locus_id"]: row for row in rows})


@pytest.mark.parametrize("native_id,aliases", [
    ("L1", {}), ("native-1", {"trgt_id": "native-1"}), ("L1", {"trgt_id": "L1"}),
    ("unknown-id", {}),
])
def test_catalog_ids_and_coordinate_fallback(tmp_path, native_id, aliases):
    rows = [locus("L1", **aliases), locus("L2", start=200)]
    result = records(tmp_path, rows, "trgt", f"chr1\t100\t130\tID={native_id};MOTIFS=AGC;STRUC=<TR>")
    assert len(result) == 1
    assert result[0]["canonical_locus_id"] == "L1"
    assert result[0]["native_locus_id"] == native_id


def test_coordinate_only_catalog_maps_to_canonical_locus(tmp_path):
    result = records(tmp_path, [locus("L1"), locus("L2", start=200)], "strdust", "chr1\t100\t130")
    assert result[0]["canonical_locus_id"] == "L1"
    assert result[0]["native_locus_id"] == "chr1:101-130"


@pytest.mark.parametrize("line,error", [
    ("chr1\t200\t230\tID=L1;MOTIFS=CAG;STRUC=<TR>", "incompatible coordinates"),
    ("chr1\t100\t130\tID=L1;MOTIFS=CCG;STRUC=<TR>", "incompatible primary motif"),
    ("chr1\t300\t330\tID=unknown;MOTIFS=CAG;STRUC=<TR>", "cannot be mapped uniquely"),
])
def test_matching_ids_do_not_bypass_catalog_checks(tmp_path, line, error):
    with pytest.raises(validate_inputs.ValidationError, match=error):
        records(tmp_path, [locus("L1"), locus("L2", start=200)], "trgt", line)


def test_native_id_collision_is_rejected_before_coordinate_fallback(tmp_path):
    with pytest.raises(validate_inputs.ValidationError, match="maps to multiple canonical loci"):
        records(tmp_path, [locus("L1"), locus("L2", start=200, trgt_id="L1")],
                "trgt", "chr1\t100\t130\tID=L1;MOTIFS=CAG;STRUC=<TR>")


def test_ambiguous_coordinates_are_rejected(tmp_path):
    with pytest.raises(validate_inputs.ValidationError, match="cannot be mapped uniquely"):
        records(tmp_path, [locus("L1"), locus("L2")], "strdust", "chr1\t100\t130")
