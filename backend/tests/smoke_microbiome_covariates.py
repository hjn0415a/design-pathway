"""Run inside the backend container against its running API.

docker exec design-pathway-backend python tests/smoke_microbiome_covariates.py
Uses temporary synthetic inputs; does not touch user workspaces.
"""

import base64
import csv
import io
import json
from pathlib import Path
import random
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def post(endpoint, payload, expected=200):
    request = Request(
        f"http://127.0.0.1:8000/api/microbiome-{endpoint}/",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    try:
        with urlopen(request, timeout=120) as response:
            status, result = response.status, json.load(response)
    except HTTPError as error:
        status, result = error.code, json.load(error)
    assert status == expected, (endpoint, status, result)
    if expected == 200:
        assert result["status"] == "success", result
        assert all(result["file_contents"].values()), result["files"]
    return result


def table(result, key):
    content = base64.b64decode(result["file_contents"][key]).decode()
    return list(csv.DictReader(io.StringIO(content)))


def main():
    rng = random.Random(42)
    with TemporaryDirectory(prefix="microbiome-covariates-") as tmp:
        root = Path(tmp)
        for directory in ("asv", "metadata", "taxonomy"):
            (root / directory).mkdir()
        samples = [f"S{i+1}" for i in range(24)]
        with (root / "asv/counts.csv").open("w") as out:
            writer = csv.writer(out)
            writer.writerow(["ASV", *samples])
            for i in range(18):
                writer.writerow([f"ASV{i+1}", *[
                    0 if rng.random() < 0.15 else rng.randint(1, 150)
                    for _ in samples
                ]])
        with (root / "metadata/metadata.csv").open("w") as out:
            writer = csv.writer(out)
            writer.writerow(["SampleID", "Group", "Age", "Batch"])
            writer.writerows([
                sample, "A" if i < 12 else "B",
                "" if i == 0 else 20 + (i * 7) % 37, "X" if i % 2 else "Y",
            ] for i, sample in enumerate(samples))
        with (root / "taxonomy/taxonomy.csv").open("w") as out:
            writer = csv.writer(out)
            writer.writerow(["Feature ID", "Genus"])
            writer.writerows([f"ASV{i+1}", f"Genus {i//2+1}"] for i in range(18))

        common = {"workspace": tmp, "group_col": "Group"}
        adjustment = {"adjust_covariates": True, "covariates": ["Age", "Batch"]}
        for endpoint in ("alpha-diversity", "beta-diversity"):
            payload = {**common}
            if endpoint == "beta-diversity":
                payload["distance_method"] = "bray"
            for adjusted in (False, True):
                result = post(endpoint, {**payload, **(adjustment if adjusted else {})})
                assert len(result["files"]) == 4
                key = "alpha_diversity_global_stats" if endpoint.startswith("alpha") else "beta_global_stats"
                rows = table(result, key)
                assert rows and all(row["p_value"] != "NA" for row in rows), rows
                if adjusted:
                    assert all(row["n_samples"] == "23" and row["n_excluded"] == "1" for row in rows), rows
                    assert all(row["covariates"] == "Age, Batch" for row in rows), rows
                print(f"PASS {endpoint}: adjusted={adjusted}", flush=True)
            for covariates in ([], ["Group"], ["Age", "Age"], ["Absent"]):
                post(endpoint, {**payload, "adjust_covariates": True, "covariates": covariates}, expected=400)
            print(f"PASS {endpoint}: invalid covariates rejected", flush=True)

        payload = {**common, "rank": "Genus", "top_n": 3}
        plain = post("taxonomy-composition", payload)
        assert len(plain["files"]) == 4
        print("PASS taxonomy composition without MaAsLin2", flush=True)
        for adjusted in (False, True):
            result = post("taxonomy-composition", {
                **payload, "run_da": True, "reference_group": "A",
                **(adjustment if adjusted else {}),
            })
            assert len(result["files"]) == 9
            settings = table(result, "da_settings_csv")[0]
            assert settings["n_samples"] == ("23" if adjusted else "24"), settings
            assert settings["n_taxa_input"] == "9", settings
            groups = table(result, "da_group_csv")
            assert groups and all(row["reference_group"] == "A" for row in groups), groups
            assert all(row["adjusted"] == str(adjusted).upper() for row in groups), groups
            print(f"PASS MaAsLin2: adjusted={adjusted}, all taxa tested despite Top N=3", flush=True)


if __name__ == "__main__":
    main()
