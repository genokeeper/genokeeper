"""The container images the genome tools run in, each pinned to a digest, and the one way to
run them.

Every third-party tool that reads the user's reads or calls runs in one of these images
(spec, "Containment of genome tools"). `scripts/bootstrap.sh` (step_images) pulls each
reference below by its digest, or builds it (`BUILT`, `build_command`) where no image of the
pinned version exists for the platform it runs on (each `IMAGES` comment says why).

Four controls, each with its anchor:
- The pin, against an image swapped upstream: its anchor comes from the digest written here,
  read from the image's registry on the day it was pinned, which a re-pushed tag cannot move
  because Docker resolves `repo@sha256:<digest>` by content and refuses other content.
- The pins of a built image, against a changed download: their anchor comes from the base
  image digests, the source's sha256 or git commit and the wheels' sha256s written in its
  Dockerfile and lists under docker/, which a re-uploaded file cannot pass because the build
  checks each before it uses it. The image's own digest is not pinned: a build is not
  byte-reproducible across Docker versions, and its digest would stop no adversary the input
  pins do not (the 2a review's ruling).
- The name of a built image, against running an image built from other inputs: its anchor
  comes from the sha256 of those inputs written in its tag here (a lock file's without its
  comment lines and blank lines, which install nothing), which an edited Dockerfile or pin
  cannot keep because `main` recomputes it from the files before every build and refuses a
  mismatch (and `tests/test_containers.py` from the committed files).
- `--network none`, against a tool's own network call carrying genotype-derived data: its
  anchor comes from our `docker run` command line, which the tool inside the container cannot
  change because the network namespace is set before its process starts; the tool's
  arguments follow the image, where Docker reads no option of its own.
"""

import contextlib
import hashlib
import os
import platform as host_platform
import shutil
import stat
import subprocess
import sys
import tempfile
from collections.abc import Iterator, Sequence
from pathlib import Path

from genokeeper.align import machine_memory, memory_limit
from genokeeper.tools import ToolFailed, gated, run_tool

# The images published for linux/amd64 only; on Apple silicon each runs under Rosetta.
PLATFORM = "linux/amd64"

# Whether this is Linux, where Docker runs the containers on the host itself, not in Docker
# Desktop's VM: a mounted file keeps the user the container wrote it as (`container_user`).
LINUX = sys.platform == "linux"

# Image name -> `repo@sha256:<digest>`, on every host but Linux x86_64 (`AMD64_IMAGES`,
# `tables`; `IMAGES` below is this host's table). The built images keep the `genomelab/` namespace and
# docker/ its `genomelab.containers` comments from before the rename to genokeeper: the
# namespace is in the step keys and calibration versions that name an image, and the files'
# digest in each tag (`build_inputs_digest`), so renaming either would rebuild every image
# and re-run its steps.
ARM64_IMAGES: dict[str, str] = {
    # DeepVariant 1.10.0, Google's own image: the digest Docker Hub's API gives for tag
    # 1.10.0 (hub.docker.com/v2/repositories/google/deepvariant/tags/1.10.0, read
    # 2026-10-19; one linux/amd64 manifest, pushed 2026-03-02).
    "deepvariant": "google/deepvariant@sha256:"
    "962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6",
    # VerifyBamID 2.0.3. Upstream (github.com/Griffan/VerifyBamID/releases) publishes
    # binaries, no image; BioContainers builds this one by bioconda from the v2.0.3 source
    # tarball (sha256 ac0189793e85eb1982f7ce7e801957b540d85caa3d7de07dcbca3f9f819e0ea6) and
    # ships the 1000 Genomes SVD resources under /usr/local/share/verifybamid2-2.0.3-0/.
    # Digest of tag 2.0.3--hc004090_0 from the quay.io API, 2026-10-19.
    "verifybamid2": "quay.io/biocontainers/verifybamid2@sha256:"
    "7f8b271e644c690fc870521e49bf542b3df1c392eb715f1e7f123e27e9d2da3c",
    # mutserve 2.0.3 and WhatsHap 2.8. Upstream publishes no image (mutserve a release zip,
    # WhatsHap PyPI wheels); BioContainers builds each by bioconda from that release. Digests
    # of tags 2.0.3--hdfd78af_0 and 2.8--py312hf731ba3_0 from the quay.io API, 2026-10-20.
    "mutserve": "quay.io/biocontainers/mutserve@sha256:"
    "d92233d837b02c1426b4472d9f33d61cd99f357acb8b61acae9bfa52f06c1756",
    "whatshap": "quay.io/biocontainers/whatshap@sha256:"
    "e50ebc2cc57c796b41248139c384d8c9d6885aa7713e3685058ddeaa9c856d78",
    # PharmCAT 3.5.1, PharmGKB's own image (github.com/PharmGKB/PharmCAT release v3.5.1,
    # 2026-12-18). Published for linux/amd64 and linux/arm64 under one OCI index: this is the
    # index's digest, the one Docker Hub's API gives for tag 3.5.1 and the registry's
    # Docker-Content-Digest (both read 2026-12-27; the index body hashes to it). The index
    # lists each platform's manifest by its own digest (amd64 sha256:8a362bb8...,
    # arm64 sha256:28416b22...), so pinning it pins both, and Docker runs the host's: native
    # on Apple silicon, no Rosetta for the JVM.
    "pharmcat": "pgkb/pharmcat@sha256:"
    "abc36e254b78ae2aae2a7dad15a21f78b210dd8061ee3f7dfc67f3f8dfebf36f",
    # OptiType 1.5.0 (GitHub tag v1.5.0; with RazerS3, YARA, GLPK and CBC) and T1K 1.0.10:
    # BioContainers builds each by bioconda from that release's GitHub tarball (sha256s
    # a59e917d... and cea98e29... in its recipes). Digests of tags 1.5.0--pyhdfd78af_1 and
    # 1.0.10--h5814d7d_0 from the quay.io API, 2026-10-20 (linux/amd64 only).
    "optitype": "quay.io/biocontainers/optitype@sha256:"
    "ce53ef12449bb8492971299044c8352ad46a43b703a86ebee155d5b99159420e",
    "t1k": "quay.io/biocontainers/t1k@sha256:"
    "250f92b6eb37f0df2abc066c4c9ddcdfe4084d9c565475d99a022713952f9a95",
    # Aldy 4.8.3 and BCyrius 2.2.0: no BioContainers or upstream image, so built here from
    # docker/ (`BUILT`) for the host's platform, each named `<version>-<inputs' sha256>`.
    "aldy": "genomelab/aldy:4.8.3-"
    "61121bdf3ef0411eaf135a9de48b7129035dd73036cb6c8e54641e85b7572aab",
    "bcyrius": "genomelab/bcyrius:2.2.0-"
    "e7d4c07589c8e635c7724c68574a08b8949de7b72a26c7e9cc007862e42a0b3e",
    # StellarPGx 1.2.8: its upstream image, linux/amd64 only (Docker Hub, read 2026-11-09).
    "stellarpgx": "twesigomwedavid/stellarpgx-dev@sha256:"
    "5d00b360e93627e8dbfca1641f4f98df1c63cfe5ef6ac6831ebde15cfc72668e",
    # Haplogrep3 3.3.2: upstream publishes a release tarball, no image, and BioContainers
    # builds 3.2.2 at newest (quay.io, read 2026-10-21); built here, with its tree baked in
    # (docker/haplogrep3.Dockerfile).
    "haplogrep3": "genomelab/haplogrep3:3.3.2-"
    "3733ddceb7ab3bff017e288b2e5a6586084e6dd29ea85142c2c069d544e2a2b7",
    # pgsc_calc v2.3.0's images, one per container label of its conf/modules.config at the
    # commit the tag points to (72ee54f2): pygscatalog pgscatalog-utils-2.0.4, plink2
    # 2.00a5.10, zstd 2-beta, report 2-beta, pyyaml 6.0, fraposa_pgsc v1.0.2. Each pinned
    # to its linux/arm64 manifest, the digest ghcr.io's registry API lists for that
    # platform in the tag's index (read 2026-10-21; the manifest bodies hash to them), so
    # pgsc_calc's arm profile runs them natively. Nextflow starts them
    # (`genokeeper.prs.pgsc.nextflow_config`); `run_container` only plink2's, for the
    # panel's ancestry positions.
    "pgsc_utils": "ghcr.io/pgscatalog/pygscatalog@sha256:"
    "91e96c0543c26b9e1bccbcc5b39fb5fe1d74ba3aa90d54278fa1075f7fed939b",
    "pgsc_plink2": "ghcr.io/pgscatalog/plink2@sha256:"
    "fa92fba77492257e9096ac9d8e27c66b6108c80a2fd33c1580642b8b39d28498",
    "pgsc_zstd": "ghcr.io/pgscatalog/zstd@sha256:"
    "bd3dd3e8c7d30f9e3d4b161f9f87108ae68fc50d357b02205364f461ef1eccfb",
    "pgsc_report": "ghcr.io/pgscatalog/report@sha256:"
    "53e9094b6c3cb5f7757e63a16c098f0a4be359f55de55054fef50dfd105e88fb",
    "pgsc_pyyaml": "ghcr.io/pgscatalog/pyyaml@sha256:"
    "67287d2d3c87b4de25040f3f0268d77c71332efc24b89140bf96770244e1cc2e",
    "pgsc_fraposa": "ghcr.io/pgscatalog/fraposa_pgsc@sha256:"
    "8fca7722c94ebd8e7b4a8b9f6eb603c12641a941a966dbf927cbe16a36710c1d",
    # Ensembl VEP 116.3 with its plugins (VEP_plugins release/116, baked in at /plugins),
    # Ensembl's own image: the OCI index digest Docker Hub's API gives for tag
    # release_116.3 and the registry's Docker-Content-Digest (both read 2026-10-23; pushed
    # 2026-10-09). The index lists linux/amd64 and linux/arm64 manifests, so it runs
    # natively on Apple silicon.
    "vep": "ensemblorg/ensembl-vep@sha256:"
    "2a46b0ba4ac544a87136aad92af92050ccbbf09098c1ce306d7e88ef7ed19aa3",
    # UCSC's bigBedToBed 482 (bioconda's ucsc-bigbedtobed, built from UCSC's kent source
    # by BioContainers), for the bootstrap's NMD Escape track. Digest of tag
    # 482--h0b57e2e_0 from the quay.io API, 2026-10-23 (linux/amd64 only).
    "ucsc_bigbedtobed": "quay.io/biocontainers/ucsc-bigbedtobed@sha256:"
    "aea2a8e7a31957eebece9a309b7aa1e487f101240eb71a4925e99a7e4c580bf5",
    # SpliceAI 1.3.1: Illumina publishes PyPI files and no image; built here from docker/
    # (`BUILT`) for linux/arm64 (`PLATFORMS`).
    "spliceai": "genomelab/spliceai:1.3.1-"
    "ea4699ff4fe9c239bd2fc38150926403d9d3871c6a4f76917f5159de5d0fc676",
    # SMNCopyNumberCaller 1.1.2 and Parascopy 1.19.0: BioContainers builds both for
    # linux/amd64 only, so built here from docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`),
    # each from an explicit conda lockfile; two images because their htslib pins differ.
    "smncaller": "genomelab/smncaller:1.1.2-"
    "7a27cc8b40616910ee1a38001a86535035f0da1ab93b52cdfa9631a34b6c7ccb",
    "parascopy": "genomelab/parascopy:1.19.0-"
    "3254559caa1352ef43e4b7f5c0c2447b2fb606b96de0e9b0d1b3976104e006b9",
    # ExpansionHunter (Illumina's source at commit 9e93322f4a, the last Apache-2.0 one, which
    # has the RFC1 motif analysis; it reports v5.0.0): built here from docker/ (`BUILT`) for
    # linux/arm64 (`PLATFORMS`), on a toolchain from an explicit conda lockfile.
    "expansionhunter": "genomelab/expansionhunter:9e93322f4a-"
    "c672ce04a77ef09c526737194c4fc169769e1e7a55c9c86a91f412b3dfb61332",
    # REViewer 0.2.7: BioContainers builds it for linux/amd64 only, so built here from docker/
    # (`BUILT`) for linux/arm64 (`PLATFORMS`), from an explicit conda lockfile.
    "reviewer": "genomelab/reviewer:0.2.7-"
    "39ba9362bcf3b27aa7996c4bb3fc98ffa4b4239b3633ae06c5e33dfcd03bf799",
    # Yleaf 4.1.6 (github.com/genid/Yleaf tag v4.1.6): no image upstream, so built here from
    # docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`), with its tree and position files.
    "yleaf": "genomelab/yleaf:4.1.6-"
    "84bce812b5fae12df9120850a55bde2fdc32c758a3f37b097a04c32d01d0b147",
    # DELLY 2.7.0 (github.com/dellytools/delly tag v2.7.0): BioContainers' image is not used,
    # so built here from docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`), from an explicit
    # conda lockfile; the image also carries the GRCh38 exclude list at
    # /opt/delly/human.hg38.excl.tsv.
    "delly": "genomelab/delly:2.7.0-"
    "2eb0c82c51c084ff964e7dcb70c24fb40537afc995ecb66aa5307348be9cfb96",
    # Dysgu 1.10.0 (github.com/kcleal/dysgu tag v1.10.0): built here from docker/ (`BUILT`) for
    # linux/arm64 (`PLATFORMS`), from an explicit conda lockfile.
    "dysgu": "genomelab/dysgu:1.10.0-"
    "ec3245ddbe8021131ce428efbc2ede74094172b9d6389a99d1a29947cdd9573e",
    # Truvari 5.5.0 (github.com/ACEnglish/truvari tag v5.5.0): built here from docker/
    # (`BUILT`) for linux/arm64 (`PLATFORMS`), from an explicit conda lockfile; it carries
    # bcftools and tabix.
    "truvari": "genomelab/truvari:5.5.0-"
    "3eae51b735f80cb2c2fd61a881f0ddb1776574f0cec444b9f955cdb1a1b4c801",
    # CNVpytor 1.3.2 (github.com/abyzovlab/CNVpytor tag v1.3.2), INSurVeyor 1.1.3
    # (github.com/kensung-lab/INSurVeyor tag 1.1.3) and Scramble 1.0.2
    # (github.com/GeneDx/scramble tag 1.0.2): BioContainers builds the first two for
    # linux/amd64 only and bioconda has no linux-aarch64 Scramble, so built here from docker/
    # (`BUILT`) for linux/arm64 (`PLATFORMS`), each from an explicit conda lockfile.
    # CNVpytor's image also carries its GRCh38 GC and mask files inside the package, where it
    # looks for them; Scramble's compiles cluster_identifier from the tag's C sources and
    # keeps its R scripts and MEI consensus at /opt/scramble/cluster_analysis/.
    "cnvpytor": "genomelab/cnvpytor:1.3.2-"
    "55ae847dc92f14854c822fe48d2a9c42be608969f55d7b00dc85c10cd4213dc0",
    "insurveyor": "genomelab/insurveyor:1.1.3-"
    "77d3b37f54cb51a565402d36de7fc246ca6b3df7b3e696841baafc97f28ccc8c",
    "scramble": "genomelab/scramble:1.0.2-"
    "d326a91826db4768d1100e4fddf6aa5e1e28e0326688df33cb0d0313ca2a752e",
    # Gauchian 1.0.2 (github.com/Illumina/Gauchian tag v1.0.2) and KILDA 1.2.3
    # (github.com/HCL-HUBL/KILDA tag v1.2.3): neither publishes an image, so built here from
    # docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`), each from an explicit conda lockfile;
    # Gauchian is pip-installed from its commit with its GRCh38 data inside the package, KILDA's
    # script and curated k-mer lists are kept at /opt/kilda/ beside jellyfish and samtools.
    "gauchian": "genomelab/gauchian:1.0.2-"
    "088d0619615e9dd9fbf23a9b430f71f91fda938fb1c826d619d6a2d815b0aced",
    "kilda": "genomelab/kilda:1.2.3-"
    "e4ca2966abbcc00c160d55d6bf7be5ea035e28184f8a17a28782c7fb30cffa31",
    # haplocheck 1.3.3 (github.com/genepi/haplocheck tag v1.3.3): BioContainers' image is
    # linux/amd64 only, so built here from docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`),
    # from an explicit conda lockfile.
    "haplocheck": "genomelab/haplocheck:1.3.3-"
    "1eb4f00b4d73c5e2927a078892fc0ecdce9bfd378f9edf67495f34adb3067d08",
    # RBCeq2 2.4.5 (github.com/limcintyre/RBCeq2 tag v2.4.5): no image upstream or at
    # BioContainers, so built here from docker/ (`BUILT`) for linux/arm64 (`PLATFORMS`), from
    # a hashed wheel list; the image carries its ISBT allele table (LABEL rbceq2.db).
    "rbceq2": "genomelab/rbceq2:2.4.5-"
    "22b06881fe842168bc71826f244faa6a3a0dba157e7d8f82931bfc807811da23",
    # fastmixture 1.3.0 (github.com/Rosemeis/fastmixture tag v1.3.0; GPL-3.0: run, never
    # redistributed): no image upstream or at BioContainers, so built here from docker/
    # (`BUILT`) for linux/arm64 (`PLATFORMS`), from its PyPI sdist by sha256.
    "fastmixture": "genomelab/fastmixture:1.3.0-"
    "9a20b1dc54ca0cfd604d4bf1da63b917573da7f7a5e124b128b450429e8b8f02",
    # hmmix 0.9.2 (github.com/LauritsSkov/Introgression-detection; no tags): no image
    # upstream or at BioContainers, so built here from docker/ (`BUILT`) for linux/arm64
    # (`PLATFORMS`), from an explicit conda lockfile (Python 3.10, bcftools, vcftools) and a
    # hashed wheel list.
    "hmmix": "genomelab/hmmix:0.9.2-"
    "ffe9a70f04f2f1a3d400ae2686dd8911c15cf2d6ccec98bdb162f407dc85b363",
}
# Images built here, not pulled: name -> the files under docker/ the build reads, its
# Dockerfile first.
BUILT: dict[str, tuple[str, ...]] = {
    "aldy": (
        "aldy.Dockerfile",
        "aldy.build-requirements.txt",
        "aldy.requirements.txt",
    ),
    "bcyrius": ("bcyrius.Dockerfile", "bcyrius.requirements.txt"),
    "haplogrep3": ("haplogrep3.Dockerfile", "haplogrep3.yaml"),
    "spliceai": ("spliceai.Dockerfile", "spliceai.requirements.txt"),
    "smncaller": ("smncaller.Dockerfile", "smncaller.lock"),
    "parascopy": ("parascopy.Dockerfile", "parascopy.lock"),
    "yleaf": ("yleaf.Dockerfile", "yleaf.lock"),
    "expansionhunter": ("expansionhunter.Dockerfile", "expansionhunter.lock"),
    "reviewer": ("reviewer.Dockerfile", "reviewer.lock"),
    "delly": ("delly.Dockerfile", "delly.lock"),
    "dysgu": ("dysgu.Dockerfile", "dysgu.lock"),
    "truvari": ("truvari.Dockerfile", "truvari.lock"),
    "cnvpytor": ("cnvpytor.Dockerfile", "cnvpytor.lock"),
    "insurveyor": ("insurveyor.Dockerfile", "insurveyor.lock"),
    "scramble": ("scramble.Dockerfile", "scramble.lock"),
    "gauchian": ("gauchian.Dockerfile", "gauchian.lock"),
    "kilda": ("kilda.Dockerfile", "kilda.lock"),
    "haplocheck": ("haplocheck.Dockerfile", "haplocheck.lock"),
    "rbceq2": ("rbceq2.Dockerfile", "rbceq2.requirements.txt"),
    "fastmixture": ("fastmixture.Dockerfile", "fastmixture.requirements.txt"),
    "hmmix": ("hmmix.Dockerfile", "hmmix.lock", "hmmix.requirements.txt"),
}
DOCKER_DIR = Path(__file__).resolve().parents[2] / "docker"
AMD64_DIR = DOCKER_DIR / "amd64"  # `AMD64_IMAGES`' own build inputs
# Image name -> the platform it is pulled and run for, beside `ARM64_IMAGES`. An image absent here is pinned by a
# multi-platform index digest and is pulled and run for the host's platform.
ARM64_PLATFORMS: dict[str, str] = {
    name: PLATFORM
    for name in (
        "deepvariant",
        "verifybamid2",
        "mutserve",
        "whatshap",
        "optitype",
        "t1k",
        "ucsc_bigbedtobed",
        "stellarpgx",
    )
} | {name: "linux/arm64" for name in ARM64_IMAGES if name.startswith("pgsc_")}
# SpliceAI's TensorFlow is published for linux/arm64 as tensorflow-cpu-aws, which its list
# pins; TensorFlow's linux/amd64 wheels need AVX, which Rosetta does not emulate.
ARM64_PLATFORMS["spliceai"] = "linux/arm64"
# The conda images are built from linux-aarch64 lockfiles.
ARM64_PLATFORMS |= dict.fromkeys(
    (
        "smncaller",
        "parascopy",
        "yleaf",
        "expansionhunter",
        "reviewer",
        "delly",
        "dysgu",
        "truvari",
        "cnvpytor",
        "insurveyor",
        "scramble",
        "gauchian",
        "kilda",
        "haplocheck",
        "hmmix",
    ),
    "linux/arm64",
)
# RBCeq2's and fastmixture's wheels (numpy, pandas, pyarrow, polars) are pinned for
# linux/arm64, and fastmixture's extensions are compiled for the build machine's CPU.
ARM64_PLATFORMS["rbceq2"] = ARM64_PLATFORMS["fastmixture"] = "linux/arm64"

# The images Linux x86_64 takes in place of the linux/arm64 ones, so that every image runs
# natively there: the same tool versions, pinned the same way. A built one reads docker/amd64/'s
# lock or wheel list, and its Dockerfile where docker/amd64/ has one, else the shared one
# (`_input`): the shared files keep their arm64 comments, because a file's digest names the
# image and an edit would rebuild it on every Mac. The other name also keeps apart the step
# caches and calibration tables of the two builds.
AMD64_IMAGES: dict[str, str] = {
    # pgsc_calc's images: the linux/amd64 manifest beside the arm64 one in the index of the
    # same tag (ghcr.io's registry API, read 2026-12-22).
    "pgsc_utils": "ghcr.io/pgscatalog/pygscatalog@sha256:"
    "5755ec47cc6d8c210be2148529269cd32901d43eed8520e1709cb11cdd23dcca",
    "pgsc_plink2": "ghcr.io/pgscatalog/plink2@sha256:"
    "2a18b4b7bbe1149af68fd97d2f38ef69974b45b6754ff9a645f20c2208f9fdb3",
    "pgsc_zstd": "ghcr.io/pgscatalog/zstd@sha256:"
    "610469c71f1ceba0200c6288e556e56de52dc780dab3f9cf9e7065a8ab0ac4ad",
    "pgsc_report": "ghcr.io/pgscatalog/report@sha256:"
    "e99a2a09968cdda8a2c6bed0bfad28cee468ab9a6f3add3bdea97d558cc1b54e",
    "pgsc_pyyaml": "ghcr.io/pgscatalog/pyyaml@sha256:"
    "eec2637fb4833fb91639b1d63329eb48df0a77f9beb572ee33a4c597c1057b9a",
    "pgsc_fraposa": "ghcr.io/pgscatalog/fraposa_pgsc@sha256:"
    "73cca1388ac0453936d5b5204813f8bdd8b5c27b0d3c7247bb9a31b275a58000",
    # Built here from docker/amd64/, each lock solved with the arm64 lock's package versions
    # (2026-12-22). One could not keep them all: bioconda's only linux-64 build of Parascopy
    # 1.19.0 needs htslib 1.23 or newer, so it runs on 1.24 (samtools too), not arm64's 1.21.
    "spliceai": "genomelab/spliceai:1.3.1-"
    "8a1950dc321e4dd57d0cff941daf55a61c6df45b34fc29f4404d1d56163d960c",
    "smncaller": "genomelab/smncaller:1.1.2-"
    "fff40ab0bce54158759a543660789dd73c843f1a764d3fc8ed9bbf6de4a9f184",
    "parascopy": "genomelab/parascopy:1.19.0-"
    "6c5f1087aaa418d54a044a1da953f0d68aff334ab40b1dd7b6e21851d02dfb8b",
    "yleaf": "genomelab/yleaf:4.1.6-"
    "43485e2002c164f172fbd73e930a19ad65c600007cffadd6d83e0f84507139b8",
    "expansionhunter": "genomelab/expansionhunter:9e93322f4a-"
    "276fa6917564e9a2b66f0bcdf47ba5424199ce8c9943bfa4bcdc4e6376a97925",
    "reviewer": "genomelab/reviewer:0.2.7-"
    "30cc11e9f2168f3493343bb7c9529b2787d889f22ff87a3295d95a70454ec349",
    "delly": "genomelab/delly:2.7.0-"
    "247c4e3c4297a746c7ab93a0205da66a49f747b99070c9fa100684335402dee6",
    "dysgu": "genomelab/dysgu:1.10.0-"
    "11b1be070f9131c98aa1bd713de220e49412ba8e0066c13358f250bc00c2ea60",
    "truvari": "genomelab/truvari:5.5.0-"
    "d0d42fb0d64c020b30c8e8221067ecf59ad4783851969b4583a70f0fb3431e12",
    "cnvpytor": "genomelab/cnvpytor:1.3.2-"
    "bdf087aa938f80413b449b2e7b32561fa3e95474ad7f09c3087f0c7d5932b000",
    "insurveyor": "genomelab/insurveyor:1.1.3-"
    "4f41a8927011db984a5ba154491896128dbca4589b64375fe4324d9c576c1f8a",
    "scramble": "genomelab/scramble:1.0.2-"
    "cfb1057284e2bb624c7ee19fcfc7c05945b1d79de47663a5500288275d3a3245",
    "gauchian": "genomelab/gauchian:1.0.2-"
    "af95e47b0114400563f8091ed6b97eb3004cdc6e71cc461015d7474d0b29fe72",
    "kilda": "genomelab/kilda:1.2.3-"
    "e62931259f5cca109e496ed18b3cf28eb95be4cea5399d2c1e95b26e9f9d7e18",
    "haplocheck": "genomelab/haplocheck:1.3.3-"
    "3471598dfa88139d8875a66684e780536a8347153c784a8bf43c0f5404bfd5c7",
    "rbceq2": "genomelab/rbceq2:2.4.5-"
    "7e48955b320a1499263c3f00a771d20360119a9e98c19fd7ce82c4c3f8455b2d",
    "fastmixture": "genomelab/fastmixture:1.3.0-"
    "422111cd64aab63ad618674ef0c7ebe519a79937f7b467b827ae113910c90cf9",
    "hmmix": "genomelab/hmmix:0.9.2-"
    "d923f999817d95528a4c719d9cc18a965cc1e2f7c18fc8c3cfc556fc68ee9885",
}


def uses_amd64(system: str, machine: str) -> bool:
    """Whether a host (`sys.platform`, `platform.machine()`) takes the x86_64 table."""
    return (system, machine) == ("linux", "x86_64")


def tables(*, amd64: bool) -> tuple[dict[str, str], dict[str, str]]:
    """The image names and their platforms, for Linux x86_64 or for every other host."""
    if not amd64:
        return ARM64_IMAGES, ARM64_PLATFORMS
    return ARM64_IMAGES | AMD64_IMAGES, dict.fromkeys(ARM64_PLATFORMS, PLATFORM)


AMD64 = uses_amd64(sys.platform, host_platform.machine())
IMAGES, PLATFORMS = tables(amd64=AMD64)


class DockerUnavailable(RuntimeError):
    """Docker is not installed or not running, or could not start the container (an image
    missing, among others); nothing was run."""


# `docker run`'s exit status when Docker itself failed and the container never ran (an image
# missing, among others). It refuses the run rather than leaving a gene unassessed; there is
# no adversary: a run without the bootstrap's images is incomplete, and the message names the
# bootstrap. A tool that itself exits 125 is refused the same way.
DOCKER_RUN_FAILED = 125
# Seconds `docker info` may take: a hung Docker Desktop answers never.
DOCKER_INFO_TIMEOUT = 60


def start_docker() -> str:
    """What to do when Docker does not run, on this host."""
    if LINUX:
        return (
            "start it (sudo systemctl start docker, or systemctl --user start docker for"
            " rootless Docker; Docker Desktop on Windows if WSL2 uses it)"
        )
    return "start Docker Desktop"


def _docker_info(*args: str) -> str:
    """`docker info` with `args`, its stdout; `DockerUnavailable` when it fails."""
    docker = shutil.which("docker")
    if docker is None:
        raise DockerUnavailable(
            "docker is not on PATH: install Docker "
            + ("Engine (docs.docker.com/engine/install)" if LINUX else "Desktop")
        )
    try:
        info = subprocess.run(
            [docker, "info", *args],
            check=False,
            capture_output=True,
            text=True,
            stdin=subprocess.DEVNULL,
            timeout=DOCKER_INFO_TIMEOUT,
        )
    except subprocess.TimeoutExpired as e:
        raise DockerUnavailable(
            "Docker did not answer: restart Docker and rerun"
            if LINUX
            else "Docker did not answer: restart Docker Desktop and rerun"
        ) from e
    if info.returncode != 0:
        said = (info.stderr.strip().splitlines() or ["docker info failed"])[-1]
        if LINUX and "permission denied" in said:
            raise DockerUnavailable(
                "this user may not use Docker: join the docker group, which gives root on"
                f" this machine, or set up rootless Docker ({said})"
            )
        raise DockerUnavailable(
            f"Docker is not running: {start_docker()} and rerun ({said})"
        )
    return info.stdout


def image_missing(name: str) -> bool:
    """Whether Docker runs but has no pinned image `name` (a lab bootstrapped before the
    image was added); False when Docker itself is not running."""
    try:
        _docker_info()
    except DockerUnavailable:
        return False
    inspect = ["docker", "image", "inspect", IMAGES[name]]
    return subprocess.run(inspect, check=False, capture_output=True).returncode != 0


# What this run holds beside its containers while the scores are computed: its Python process
# 4.0 GB and Nextflow's Java 0.6 GB, measured on HG003 on Linux (BR-181), and a little over.
OWN_MEMORY = 5 * 2**30


def limited_memory() -> int | None:
    """The bytes a memory limit on this run (`align.memory_limit`), a systemd unit's for example,
    leaves its containers: the limit less `OWN_MEMORY`, at least half of it. None where no limit
    holds them: there is none, or the containers lie outside it, as rootful Docker's do and those
    in Docker Desktop's VM; under rootless Docker they are the caller's own."""
    if not LINUX or (limit := memory_limit()) >= machine_memory():
        return None
    if container_user() != "0:0":
        return None
    return max(limit - OWN_MEMORY, limit // 2)


def docker_memory() -> int:
    """The bytes of memory the containers may use: what Docker's VM has (`docker info` MemTotal),
    on Linux without Docker Desktop the host's, or less under a limit (`limited_memory`)."""
    total = int(_docker_info("--format", "{{.MemTotal}}"))
    return min(total, limited_memory() or total)


def more_memory(memory: int) -> str:
    """What raises `memory`, the containers' (`docker_memory`), by what bounds it: the run's own
    limit, or Docker's memory."""
    if memory == limited_memory():
        return (
            "raise the memory limit this run is under (systemd, a container) to"
            f" {(16 * 2**30 + OWN_MEMORY) / 2**30:.0f} GiB or more"
        )
    return (
        "raise it in Docker Desktop (Settings, Resources); without Docker Desktop it is this"
        " machine's whole memory"
    )


def container_user() -> str | None:
    """The user a container runs as on native Linux, so that what it writes to a mounted
    folder is the caller's: the caller's own id, or 0 under rootless Docker, which maps the
    container's root to the caller and every other id to one the caller does not own. None
    elsewhere: Docker Desktop maps every write to the caller, and the image's user stays."""
    if not LINUX:
        return None
    options = _docker_info("--format", "{{.SecurityOptions}}")
    return "0:0" if "name=rootless" in options else f"{os.getuid()}:{os.getgid()}"


# The check's writes: files, each opened again for every line appended to it. The fault follows
# a file's last close: Docker VMM then tells the container's kernel a size that can be out of
# date, and the next append lands there. On a second Mac that has it, files held open while
# they were appended to came out whole in 72 of 72, and 8 files written as here were damaged in
# 20 rounds of 20, but only 76 files of the 160, and one of the 8 in two rounds. At that rate
# 8 files would all pass about once in 170 rounds, and 24 about once in 5 million (BR-055).
APPEND_IMAGE = "pgsc_zstd"
APPEND_FILES = 24
APPEND_LINES = 400
# What the check's script ends with when an append fails, whatever the reason; `docker run`
# itself ends with 1 when it cannot reach Docker, and with 125 to 127 when it cannot start
# the container.
APPEND_FAILED = 3
_ENGINE = (
    "in Docker Desktop (Settings, General, Virtual Machine Options) change Docker VMM to"
    " Apple Virtualization framework"
)
_appends_checked = False


def check_appends(folder: Path) -> None:
    """Refuse (`DockerUnavailable`) a Docker whose shared folders damage a file a
    container appends to, or fail the append, before the first container of this process
    that writes to one, `folder`. The check runs in one small image native to Apple
    silicon, never in the step's own: an emulated Intel one suffers the fault too, and an
    earlier form of the check missed it there. Some tools append to their outputs, and
    with Docker Desktop's docker-vmm engine bytes went missing with no error (BR-055). The
    files are compared here, on the host. Native Linux mounts the folder itself: nothing
    to check."""
    global _appends_checked
    if _appends_checked or LINUX:
        return
    with tempfile.TemporaryDirectory(dir=folder, prefix=".append-") as tmp:
        script = (
            f"for f in $(seq {APPEND_FILES}); do for i in $(seq {APPEND_LINES}); do"
            f' echo "$f $i" >> /check/$f || exit {APPEND_FAILED}; done; done'
        )
        try:
            _run_docker(
                APPEND_IMAGE,
                [
                    "docker", "run", "--rm", "--network", "none", "--pull", "never",
                    "--platform", PLATFORMS[APPEND_IMAGE],
                    "--mount", _mount(Path(tmp), "/check", read_only=False),
                    "--entrypoint", "/bin/sh", IMAGES[APPEND_IMAGE], "-c", script,
                ],
            )  # fmt: skip
        except ToolFailed as e:
            if e.returncode != APPEND_FAILED:
                raise
            said = (e.stderr or "").strip().splitlines() or ["no error given"]
            for path in (folder, *folder.parents):
                # Staging folders, deleted when the step, QC or the phasing fails.
                if path.name.startswith((".building-", ".qc-", ".phase-")):
                    folder = path.parent
            raise DockerUnavailable(
                f"a container could not append to a file in a shared folder: {said[-1]}."
                f" Check the free space in {folder} first; then, if Docker's engine is"
                f" Docker VMM, which has been seen to refuse appends, {_ENGINE}; and rerun"
            ) from e
        whole = all(
            (Path(tmp) / str(f)).read_bytes()
            == b"".join(b"%d %d\n" % (f, i) for i in range(1, APPEND_LINES + 1))
            for f in range(1, APPEND_FILES + 1)
        )
    if not whole:
        raise DockerUnavailable(
            "Docker damages files its containers append to in a shared folder, so results"
            f" would be wrong without an error: {_ENGINE}, and rerun"
        )
    _appends_checked = True


def empty(path: Path | str, folder: int | None = None) -> None:
    """Empty the file `path` (in the open folder `folder`) that is about to be deleted. On a
    Mac Docker's virtual machine keeps a shared file open, so a deleted one keeps its space
    until Docker restarts; an empty one has none (BR-120). Left as it is: a link, whose
    target is another file, one with a second name, and one that cannot be opened."""
    with contextlib.suppress(OSError):
        fd = os.open(path, os.O_WRONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=folder)
        try:
            opened = os.fstat(fd)
            if stat.S_ISREG(opened.st_mode) and opened.st_nlink == 1:
                os.ftruncate(fd, 0)
        finally:
            os.close(fd)


def delete_shared(folder: Path, *, ignore_errors: bool = False) -> None:
    """`shutil.rmtree` for a folder whose files a container used: each is emptied first
    (`empty`). No link is followed, so nothing outside `folder` is reached."""
    with contextlib.suppress(OSError):
        for _, _, names, opened in os.fwalk(folder):
            for name in names:
                empty(name, opened)
    shutil.rmtree(folder, ignore_errors=ignore_errors)


@contextlib.contextmanager
def shared_folder(parent: Path, prefix: str) -> Iterator[Path]:
    """A temporary folder in `parent` for a container's files, deleted by `delete_shared`."""
    folder = Path(tempfile.mkdtemp(dir=parent, prefix=prefix))
    try:
        yield folder
    finally:
        delete_shared(folder)


def _mount(host: Path, target: str, *, read_only: bool) -> str:
    source = str(host.resolve())
    if "," in source or "," in target:
        raise ValueError(f"a mount path with a comma: {source} -> {target}")
    option = f"type=bind,source={source},target={target}"
    return f"{option},readonly" if read_only else option


def run_container(
    name: str,
    args: Sequence[str],
    *,
    mounts: Sequence[tuple[Path, str, bool]],
    platform: str | None = None,
    label: str | None = None,
) -> None:
    """Run `args` in the pinned image `name`, offline, with `mounts` as (host path, container
    path, read-only) bind mounts; behind the core gate as `label` when given.

    The image is never pulled here (`--pull never`): the bootstrap pulls and checks it.
    Raises `DockerUnavailable` when `docker info` fails or Docker cannot start the container
    (`DOCKER_RUN_FAILED`) or damages what one appends to (`check_appends`), `ToolFailed`
    (with the container's stderr) when the tool fails, and `ValueError` for a mount path
    Docker would misread."""
    user = container_user()
    if user is None:
        _docker_info()
    command = ["docker", "run", "--rm", "--network", "none", "--pull", "never"]
    if user is not None:
        # An id no image knows has no home: a tool that writes a cache there finds /tmp.
        command += ["--user", user, "--env", "HOME=/tmp"]
    if platform is not None:
        command += ["--platform", platform]
    for host, target, read_only in mounts:
        command += ["--mount", _mount(host, target, read_only=read_only)]
    command += [IMAGES[name], *args]
    for host, _, read_only in mounts:
        if not read_only:
            check_appends(host)
            break
    _run_docker(name, gated(label, command) if label is not None else command)


def _run_docker(name: str, command: list[str]) -> None:
    """Run the `docker run` of the image `name`; `DockerUnavailable` when Docker cannot
    start it."""
    try:
        run_tool(command)
    except ToolFailed as e:
        if e.returncode != DOCKER_RUN_FAILED:
            raise
        # Docker's own error line, which a gate's notice may precede; else the first line.
        lines = [s for s in (e.stderr or "").splitlines() if s.strip()]
        said = next(
            (s for s in lines if s.startswith("docker:")), lines[0] if lines else ""
        )
        raise DockerUnavailable(
            f"Docker could not start {IMAGES[name]} ({said.strip()}):"
            " run scripts/bootstrap.sh"
        ) from e


def _installed(file: str, data: bytes) -> bytes:
    """`data` as it decides what the build installs: a lock file (`.txt`, `.lock`) without
    its comment lines and blank lines, which install nothing; any other file whole (a
    Dockerfile's `# syntax=` line matters, a copied configuration file is installed as it
    is). A `#` inside a line stays: a conda lock carries each package's md5 after one."""
    if not file.endswith((".txt", ".lock")):
        return data
    lines = data.splitlines(keepends=True)
    return b"".join(x for x in lines if x.strip() and not x.lstrip().startswith(b"#"))


def _input(file: str, *, amd64: bool) -> Path:
    """The build input `file`: docker/amd64/'s own for Linux x86_64 where it has one."""
    own = DOCKER_DIR / AMD64_DIR.name / file
    return own if amd64 and own.is_file() else DOCKER_DIR / file


def build_inputs_digest(name: str, *, amd64: bool | None = None) -> str:
    """The sha256 over a `BUILT` image's input files, each file's name and its bytes in
    order (a lock file's without comment lines, `_installed`), so an edit to what the build
    installs names another image and an edit to a lock file's comments does not. For Linux
    x86_64 or not as `amd64` says (this host when None)."""
    amd64 = AMD64 if amd64 is None else amd64
    digest = hashlib.sha256()
    for file in BUILT[name]:
        digest.update(file.encode() + b"\0")
        digest.update(_installed(file, _input(file, amd64=amd64).read_bytes()) + b"\0")
    return digest.hexdigest()


def build_command(name: str, *, amd64: bool | None = None) -> list[str]:
    """The `docker build` of a `BUILT` image, tagged with its `IMAGES` name, for its
    `PLATFORMS` platform where it has one, else the host's (every base image is a
    multi-platform index pinned by digest). An `AMD64_IMAGES` one has docker/amd64/ as its
    context, where the Dockerfile's `COPY` finds the x86_64 lists."""
    amd64 = AMD64 if amd64 is None else amd64
    images, platforms = tables(amd64=amd64)
    platform = ["--platform", platforms[name]] if name in platforms else []
    own = amd64 and name in AMD64_IMAGES
    return [
        "docker", "build", *platform, "--tag", images[name],
        "--file", str(_input(BUILT[name][0], amd64=amd64)),
        str(DOCKER_DIR / AMD64_DIR.name if own else DOCKER_DIR),
    ]  # fmt: skip


def main(argv: Sequence[str] | None = None) -> int:
    """`python -m genokeeper.containers build NAME`: build a `BUILT` image (the bootstrap's
    step_images runs it for an image it lacks)."""
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 2 or args[0] != "build" or args[1] not in BUILT:
        print(
            f"usage: python -m genokeeper.containers build {{{','.join(BUILT)}}}",
            file=sys.stderr,
        )
        return 2
    if build_inputs_digest(args[1]) != IMAGES[args[1]].rsplit("-", 1)[1]:
        print(
            f"docker/ holds other inputs than {IMAGES[args[1]]} was named for:"
            " restore them, or rename the image in genokeeper.containers.IMAGES",
            file=sys.stderr,
        )
        return 1
    return subprocess.run(build_command(args[1]), check=False).returncode


if __name__ == "__main__":
    sys.exit(main())
