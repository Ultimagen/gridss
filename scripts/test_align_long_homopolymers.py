"""Strand of contigs realigned by align_long_homopolymers.py (BIOIN-3413).

Run in the gridss image: python3 -m pytest scripts/test_align_long_homopolymers.py
"""
import os
import random
import sys

import pysam
import pytest
from Bio.Seq import Seq

sys.path.insert(0, os.path.dirname(__file__))
import align_long_homopolymers as alh  # noqa: E402

random.seed(1)
# no homopolymer longer than 3 in the random part
_BASES = []
while len(_BASES) < 2000:
    b = random.choice("ACGT")
    if _BASES[-3:] != [b] * 3:
        _BASES.append(b)
REF = "".join(_BASES[:1000]) + "A" * 15 + "".join(_BASES[1000:])
START = 950  # 0-based reference start of the aligned part
CLIPS = {
    "global": REF[START - 12 : START],  # clipped bases match the reference: global alignment (choice 0 / 2)
    "local": "".join(random.choice("CG") for _ in range(12)),  # they do not: local alignment (choice 1 / 3)
}


def _contig_sequence(mode):
    """12 soft-clipped bases, then the reference around the homopolymer with 13 instead of 15 A."""
    return CLIPS[mode] + REF[START:1000] + "A" * 13 + REF[1015:1080]


def _write_inputs(tmp_path, records):
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{REF}\n")
    pysam.faidx(str(ref))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(REF)}]}
    bam = tmp_path / "in.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for name, seq, is_reverse in records:
            r = pysam.AlignedSegment(out.header)
            r.query_name = name
            r.query_sequence = seq
            r.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + 10 + i % 30) for i in range(len(seq))))
            r.reference_id = 0
            r.reference_start = START
            # with 4D the script fetches exactly the reference the read covers (the read is 2 A short of 15 A)
            r.cigarstring = f"12S50M4D{len(seq) - 62}M"
            r.mapping_quality = 60
            r.is_reverse = is_reverse
            out.write(r)
    pysam.index(str(bam))
    return bam, ref


def _realign(tmp_path, records):
    bam, ref = _write_inputs(tmp_path, records)
    out = tmp_path / "out.bam"
    _, n_homopolymer, choices, _ = alh.realign_homopolymers(str(bam), str(out), str(ref), homopolymer_length=10)
    with pysam.AlignmentFile(str(out)) as f:
        return n_homopolymer, choices, {r.query_name: r for r in f.fetch(until_eof=True)}


@pytest.mark.parametrize("is_reverse", [False, True])
@pytest.mark.parametrize(("mode", "choice"), [("global", 0), ("local", 1)])
def test_original_orientation_keeps_strand(tmp_path, is_reverse, mode, choice):
    """Choices 0/1 align the record as stored: strand, sequence and qualities stay."""
    seq = _contig_sequence(mode)
    n, choices, out = _realign(tmp_path, [("c", seq, is_reverse)])
    assert n == 1 and choices[choice] == 1
    r = out["c"]
    assert r.is_reverse == is_reverse
    assert r.query_sequence == seq
    assert "13I" not in r.cigarstring and "D" in r.cigarstring  # the 2 missing A are a deletion


@pytest.mark.parametrize("is_reverse", [False, True])
@pytest.mark.parametrize(("mode", "choice"), [("global", 2), ("local", 3)])
def test_reverse_complement_flips_strand(tmp_path, is_reverse, mode, choice):
    """Choices 2/3 align the reverse complement: sequence and qualities are reversed and the strand flips."""
    seq = str(Seq(_contig_sequence(mode)).reverse_complement())
    bam_quals = [10 + i % 30 for i in range(len(seq))]
    n, choices, out = _realign(tmp_path, [("c", seq, is_reverse)])
    assert n == 1 and choices[choice] == 1
    r = out["c"]
    assert r.is_reverse == (not is_reverse)
    assert r.query_sequence == _contig_sequence(mode)
    assert list(r.query_qualities) == bam_quals[::-1]


def test_moved_alignment_is_returned(tmp_path):
    seq = _contig_sequence("global")
    bam, ref = _write_inputs(tmp_path, [("c", seq, False)])
    *_, moved = alh.realign_homopolymers(str(bam), str(tmp_path / "out.bam"), str(ref), homopolymer_length=10)
    with pysam.AlignmentFile(str(tmp_path / "out.bam")) as f:
        r = next(f.fetch(until_eof=True))
    assert moved == {("c", "chr1", START + 1, "+", f"12S50M4D{len(seq) - 62}M"): (*alh._alignment(r), 60, None)}
    assert "H" not in r.cigarstring  # so _alignment(r) is also the record's own CIGAR


def _record(header, name, chrom, pos, is_reverse, cigar, sa):
    r = pysam.AlignedSegment(header)
    r.query_name, r.reference_id, r.reference_start = name, 0 if chrom == "chr1" else 1, pos - 1
    r.query_sequence, r.cigarstring, r.mapping_quality, r.is_reverse = "A" * 100, cigar, 60, is_reverse
    r.set_tag("SA", sa)
    return r


def test_update_sa_tag_follows_moved_alignments():
    """The supplementary of contig c on chr2 moved from 5001 to 5003 and flipped strand; SA entries pointing to it
    follow it. Other entries, and the same position in another contig, stay."""
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 10000}, {"SN": "chr2", "LN": 10000}]})
    moved = {("c", "chr2", 5001, "+", "60S40M"): ("chr2", 5003, "-", "62S38M", 60, 2),
             ("c", "chr1", 1001, "+", "60M40S"): ("chr1", 1001, "+", "58M42S", 60, None)}
    primary = _record(header, "c", "chr1", 1001, False, "60M40S", "chr2,5001,+,60S40M,60,0;chr2,7001,+,70S30M,60,1;")
    supp = _record(header, "c", "chr2", 7001, False, "70S30M", "chr1,1001,+,60M40S,60,3;")
    other = _record(header, "d", "chr1", 1001, False, "60M40S", "chr2,5001,+,60S40M,60,0;")
    assert alh.update_sa_tag(primary, moved) == 1
    assert primary.get_tag("SA") == "chr2,5003,-,62S38M,60,2;chr2,7001,+,70S30M,60,1;"
    assert alh.update_sa_tag(supp, moved) == 1
    assert supp.get_tag("SA") == "chr1,1001,+,58M42S,60,3;"  # no NM on the moved record: the old NM stays
    assert alh.update_sa_tag(other, moved) == 0
    assert other.get_tag("SA") == "chr2,5001,+,60S40M,60,0;"


def test_update_sa_tag_matches_hard_clipped_entries():
    """GRIDSS writes hard clips in SA CIGARs: they match the moved alignment, which is written with its own CIGAR."""
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 10000}]})
    moved = {("c", "chr1", 5001, "+", "40S60M"): ("chr1", 5003, "+", "42H58M", 60, 0)}
    primary = _record(header, "c", "chr1", 1001, False, "60M40S", "chr1,5001,+,40H60M,60,0;")
    assert alh.update_sa_tag(primary, moved) == 1
    assert primary.get_tag("SA") == "chr1,5003,+,42H58M,60,0;"  # NM 0 is kept as 0


def test_update_sa_tag_leaves_empty_tag():
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 10000}]})
    moved = {("c", "chr1", 5001, "+", "40S60M"): ("chr1", 5003, "+", "42S58M", 60, 1)}
    r = _record(header, "c", "chr1", 1001, False, "60M40S", "")
    assert alh.update_sa_tag(r, moved) == 0
    assert r.get_tag("SA") == ""
