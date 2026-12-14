"""Download selected CC0 Bruker 31P/19F data and related 1H/13C experiments.

    python3 scripts/fetch-multinuclear.py
    python3 scripts/fetch-multinuclear.py --verify  # offline

Raw acqus/fid are under target/multinuclear/input/<case>/<experiment>/.
The deposited procs/1r traces are under reference/ in the same layout.
Use reference/ only for comparisons. The traces come from the same FIDs
and provide no independent shift assignments. index.tsv gives
each DOI, source ID or archive member, and acquisition metadata.

CORA, A. Sherstiuk et al., doi:10.34810/data1275 v1.4 (palladium complexes
and free phosphines) and doi:10.34810/data1278 v1.2 (photoswitches).
See doi:10.1021/acs.inorgchem.3c04423 and doi:10.1039/D3DT04246D.
Use deposited sample names. PSS mixtures differ from single compounds.
31P-1H denotes proton-decoupled 31P. A configured second channel alone
does not imply decoupling. Check the pulse sequence in each acquisition.
Two local labels follow PULPROG where archive folder names disagree.
See https://nmrcore.chem.kuleuven.be/facilities/experiments_in_automation.php.
Some groups span different fields. data1278-6oo lists Tol for 19F and
CDCl3 for the other nuclei, so do not assume identical sample conditions.
data1278-1oo has procs but no 1r for 19F.

The individual Chemotion DOIs below provide proton-decoupled 19F examples.
GRO.data doi:10.25625/AQY3SI v6.0 contains fluorobenzene in a DNP study.
Its 300 K pair is useful for spacings only. The 19F procs has a proton
reference frequency and the archive names CCl4 while acqus reports CDCl3.
Extracting these two spectra requires bsdtar (libarchive with RAR5).

All listed deposits use https://creativecommons.org/publicdomain/zero/1.0/.
The Dataverse license field and Chemotion rel=license links were checked
against the original records. Only the four named data files are retained.
"""
import argparse
import hashlib
import io
import re
import shutil
import subprocess
import time
import zipfile
from functools import lru_cache
from http.client import IncompleteRead
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1] / "target/multinuclear"
MANIFEST_SHA256 = "b8efd49e1b617f80924f06af889d6d8bbfb5763606dae5ba3814f3f737090174"
FILES = ("acqus", "fid", "pdata/1/procs", "pdata/1/1r")
# CORA file IDs in the order acqus, fid, procs, 1r. One 1r is absent.
CORA = {
    "data1275-2DTE-C6F5-Pd": {
        "31P-1H": (93541, 93795, 93568, 93457),
        "19F": (92686, 93032, 92776, 92656),
        "1H": (90246, 90389, 90459, 90103),
        "13C": (90276, 90028, 89980, 90113),
    },
    "data1275-PSS_2DTE-c-C6F5-Pd": {
        "31P-1H": (92798, 93312, 93263, 93953),
        "31P": (93665, 93590, 93305, 93370),
        "19F": (93630, 93940, 92683, 92673),
    },
    "data1275-DTE-C6F5": {
        "31P-1H": (93504, 92786, 92712, 93812),
        "19F": (94403, 92617, 93788, 93271),
        "1H": (89812, 89949, 90150, 90005),
        "13C": (90200, 89926, 89934, 90712),
    },
    "data1275-2DTE-COCF3-Pd": {
        "31P-1H": (93751, 92636, 93696, 92809),
        "19F": (92752, 94410, 92820, 93745),
        "1H": (90656, 90237, 90370, 89910),
        "13C": (90489, 90793, 89817, 90444),
    },
    "data1275-DTE-COCF3": {
        "31P-1H": (93281, 93578, 92659, 94202),
        "19F": (93685, 93903, 93607, 94016),
        "1H": (89816, 89786, 90718, 90705),
        "13C": (90516, 90448, 90665, 89933),
    },
    "data1275-PSS_2DTE-c-COCF3-Pd": {
        "31P-1H": (94356, 93702, 94244, 92779),
        "31P": (94131, 93694, 93540, 92640),
        "19F": (94044, 93762, 92711, 92959),
    },
    "data1275-DTE-Ph": {
        "31P-1H": (94349, 93617, 92775, 92893),
        "1H": (90600, 90106, 90236, 89852),
        "13C": (90156, 89891, 90731, 90112),
    },
    "data1275-2DTE-Ph-Pd": {
        "31P-1H": (93627, 94231, 93037, 94021),
        "1H": (90221, 90681, 90302, 90191),
        "13C": (90204, 90174, 90013, 90790),
    },
    "data1275-PSS_2DTE-c-Ph-Pd": {
        "31P-1H": (94093, 93871, 93268, 93438),
        "31P": (93054, 93262, 92815, 93227),
    },
    "data1275-PSS_DTE-c-Ph": {
        "31P": (93845, 93626, 93360, 93379),
        "1H": (90187, 89881, 90418, 90348),
    },
    "data1275-PSS_DTE-o-Ph": {
        "31P-1H": (92914, 94304, 92912, 92969),  # zgig30 in the 31P folder
        "1H": (90018, 90339, 90608, 90764),
    },
    "data1278-1oo": {
        "31P-1H": (94540, 94496, 94959, 94833),
        "19F": (95297, 94779, 94918),
        "1H": (95204, 94576, 94811, 95278),
        "13C": (94587, 94650, 95334, 95206),
    },
    "data1278-4oo": {
        "31P": (94575, 95341, 94769, 94750),  # zg30 in the 31P.1H. folder
        "19F": (94622, 95222, 94865, 94462),
        "1H": (94747, 94590, 95302, 95211),
        "13C": (95231, 94845, 95060, 95304),
    },
    "data1278-6oo": {
        "31P-1H": (94810, 94673, 94973, 94442),
        "19F": (94841, 94974, 95016, 94771),
        "1H": (95086, 95209, 94948, 94441),
        "13C": (95264, 94800, 94738, 95239),
    },
}
CHEMOTION = {
    753839: (
        "2-(2-fluoro-4-propylphenyl)-5,5-dimethyl-1,3,2-dioxaborinane",
        "10.14272/WEAAZHZJJSQDNF-UHFFFAOYSA-N/CHMO0000597.1", "X26798/17/",
        "e32070522a45bed39548f6625f25a0e45dfe7bd0d22065783d644c4de71fa156",
    ),
    753681: (
        "3-[4-(trifluoromethyl)phenyl]thiophene",
        "10.14272/ODBMKCKBKQEWKI-UHFFFAOYSA-N/CHMO0000597.2", "X26753/17/",
        "da71469fc43df6a749a48f89759afe8e010883a0510a4368676e67fa9784ee6d",
    ),
    752951: (
        "4,5-difluorobenzene-1,2-diamine",
        "10.14272/PPWRHKISAQTCCG-UHFFFAOYSA-N/CHMO0000597", "X25830/17/",
        "3438af35f5704434c607be001efe9bc9e1631dc7417e03165d9be047099ca0c6",
    ),
    750243: (
        "4-bromo-5,6-difluoro-2,1,3-benzothiadiazole",
        "10.14272/DCOCBAPOTJSREK-UHFFFAOYSA-N/CHMO0000597.1", "X23809/10/",
        "2434c6bef26aaf7540ff430cf4f1b1771ff88de938d2147794e117fabac8606c",
    ),
}


def panel():
    for case, experiments in CORA.items():
        dataset, sample = case.split("-", 1)
        doi = "10.34810/" + dataset
        for experiment, ids in experiments.items():
            urls = [f"https://dataverse.csuc.cat/api/access/datafile/{i}" for i in ids]
            yield case, sample, experiment, doi, urls, "", ""

    for number, (sample, doi, prefix, digest) in CHEMOTION.items():
        url = f"https://www.chemotion-repository.net/api/v1/public/download/attachment?id={number}"
        yield f"chemotion-{number}", sample, "19F", doi, [url] * 4, prefix, digest

    url = "https://data.goettingen-research-online.de/api/access/datafile/107104"
    digest = "37c0c7397dbbb3054d7750e05a47d9e958bae1fd4b9000a5c5f5f4c1e2dfc92d"
    for i, nucleus in enumerate(("19F", "1H"), 1):
        prefix = f"1D 19F and 1H NMR Spectra/1H_Fluorobenzene_in_CCl4/{i}/"
        yield "gro-107104-300K", "Fluorobenzene", nucleus, "10.25625/AQY3SI", [url] * 4, prefix, digest


@lru_cache(maxsize=1)  # Reuse one public archive across consecutive member reads.
def fetch(url, digest):
    for attempt in range(4):
        time.sleep(0.3)
        try:
            with urlopen(url, timeout=75) as response:
                data = response.read()
            break
        except HTTPError as error:
            if error.code not in (429, 500, 502, 503, 504) or attempt == 3:
                raise
        except (URLError, TimeoutError, ConnectionError, IncompleteRead):
            if attempt == 3:
                raise
        time.sleep(2 ** (attempt + 1))
    if digest and hashlib.sha256(data).hexdigest() != digest:
        raise SystemExit(f"{url}: archive differs from the pinned version")
    return data


def collect(verify):
    files = {}
    rows = [["case", "sample", "experiment", "doi", "NUC1", "NUC2", "PULPROG", "SOLVENT",
             "BF1_MHz", "O1_Hz", "SW_h_Hz", "TD", "DTYPA", "GRPDLY", "TE_K",
             "acqus_url", "fid_url", "procs_url", "1r_url", "archive_directory", "comparison"]]
    for case, sample, experiment, doi, urls, prefix, digest in panel():
        subdir = Path(case, experiment)
        for member, url in zip(FILES, urls):
            kind = "reference" if member.startswith("pdata/") else "input"
            local = Path(kind, subdir, Path(member).name)
            path = ROOT / local
            if not path.is_file():
                if verify:
                    raise SystemExit(f"Missing {path}")
                data = fetch(url, digest)
                if prefix and data.startswith(b"PK"):
                    with zipfile.ZipFile(io.BytesIO(data)) as archive:
                        data = archive.read(prefix + member)
                elif prefix:
                    tar = shutil.which("bsdtar") or "tar"
                    data = subprocess.run([tar, "-xOf", "-", prefix + member], input=data,
                                          stdout=subprocess.PIPE, check=True).stdout
                path.parent.mkdir(parents=True, exist_ok=True)
                part = path.with_suffix(".partial")
                part.write_bytes(data)
                part.replace(path)
            files[local.as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()

        raw = ROOT / "input" / subdir
        text = (raw / "acqus").read_text(encoding="latin-1")
        params = {k: v.strip(" <>") for k, v in re.findall(r"^##\$(\w+)= *(.+)$", text, re.M)}
        if params["NUC1"] != experiment.split("-")[0]:
            raise SystemExit(f"{raw}: observed nucleus differs from the archive label")
        names = ("NUC1", "NUC2", "PULPROG", "SOLVENT", "BF1", "O1", "SW_h", "TD", "DTYPA", "GRPDLY", "TE")
        fields = [params[k] for k in names]
        sources = urls + [""] * (len(FILES) - len(urls))
        comparison = "processed trace" if sources[3] else "no 1r"
        if case == "gro-107104-300K":
            comparison = "spacings only"
        rows.append([case, sample, experiment, f"https://doi.org/{doi}", *fields, *sources,
                     prefix, comparison])
        print(subdir, params["PULPROG"], flush=True)

    index = "".join("\t".join(row) + "\n" for row in rows).encode()
    files["index.tsv"] = hashlib.sha256(index).hexdigest()
    manifest = "".join(f"{files[k]}  {k}\n" for k in sorted(files)).encode()
    return {"index.tsv": index, "SHA256SUMS": manifest}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--verify", action="store_true", help="verify offline without writing")
    args = parser.parse_args()
    output = collect(args.verify)
    if hashlib.sha256(output["SHA256SUMS"]).hexdigest() != MANIFEST_SHA256:
        raise SystemExit("Changed multinuclear panel. Check cached files or upstream revisions.")
    for name, data in output.items():
        path = ROOT / name
        if args.verify:
            if not path.is_file() or path.read_bytes() != data:
                raise SystemExit(f"Missing or changed {path}")
        else:
            path.write_bytes(data)
    print(f"Verified {len(output['SHA256SUMS'].splitlines())} files.")


if __name__ == "__main__":
    main()
