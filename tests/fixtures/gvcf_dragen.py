"""DRAGEN's gVCF shapes on the mini reference of `gvcf_mini`; every value is invented.

The shapes (field names, filters, how a header names its caller) were read off four public
GIAB files of DRAGEN 3.7.6, 4.0.3, 4.2.7 and 4.4.7:

- a reference block: `REF <NON_REF>`, FILTER `PASS` or a name of its own (`LowGQ`),
  `END=`, FORMAT `GT:AD:DP:GQ:MIN_DP`, DP the block's median;
- a variant record ends its ALTs with `<NON_REF>` and carries `AF`, not `VAF`, and `GP`;
- the header declares neither `RefCall` nor `NoCall`, and names the version twice: the hash
  table's build first, then the run's;
- `##ML=` is in the headers of 4.0.3 and later, which used the machine-learning step.
"""

from fixtures.gvcf_mini import ref

HASH_TABLE = (
    "##DRAGENCommandLine=<ID=HashTableBuild,"
    'Version="SW: 01.003.044.4.4.1, HashTableVersion: 8",CommandLineOptions="x">\n'
)
COMMAND = (
    '##DRAGENCommandLine=<ID=dragen,Version="SW: 13.021.779.4.4.7, HW: 13.021.779",'
    'CommandLineOptions="--output-directory /home/jane --RGSM JaneDoe">\n'
)
ML = "##ML=PackageVersion=15\n"
HEADER = f"""##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowGQ,Description="x">
##FILTER=<ID=DRAGENSnpHardQUAL,Description="x">
##INFO=<ID=END,Number=1,Type=Integer,Description="x">
##INFO=<ID=MQ,Number=1,Type=Float,Description="x">
##FORMAT=<ID=GT,Number=1,Type=String,Description="x">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="x">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="x">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="x">
##FORMAT=<ID=GP,Number=G,Type=Float,Description="x">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="x">
{HASH_TABLE}{COMMAND}{ML}##source=DRAGEN_SNV
"""


def block(
    contig: str,
    start: int,
    end: int,
    *,
    gq: int = 60,
    min_dp: int = 17,
    gt: str = "0/0",
    filt: str = "PASS",
) -> str:
    """A reference block over `start..end` (1-based, inclusive)."""
    depth = min_dp + 5  # the block's median, which nothing may read as its depth
    return (
        f"{contig}\t{start}\t.\t{ref(contig, start)}\t<NON_REF>\t.\t{filt}\tEND={end}"
        f"\tGT:AD:DP:GQ:MIN_DP\t{gt}:{depth},0:{depth}:{gq}:{min_dp}"
    )


def variant(
    contig: str,
    pos: int,
    alts: list[str],
    *,
    gt: str,
    ad: list[int],
    gq: int = 47,
    ref_len: int = 1,
    filt: str = "PASS",
    af: str | None = None,
) -> str:
    """A variant record; AD lists REF and `alts`, and the unseen allele's 0 is added."""
    depth = sum(ad)
    fractions = af or ",".join(f"{n / depth:.3f}" for n in [*ad[1:], 0])
    return (
        f"{contig}\t{pos}\t.\t{ref(contig, pos, ref_len)}"
        f"\t{','.join([*alts, '<NON_REF>'])}\t50\t{filt}\tMQ=60\tGT:AD:AF:DP:GQ"
        f"\t{gt}:{','.join(map(str, [*ad, 0]))}:{fractions}:{depth}:{gq}"
    )
