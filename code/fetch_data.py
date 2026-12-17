"""Fetch the public inputs of C4 at pinned commits and write a manifest.

Run:  python3 -I code/fetch_data.py data/raw
Each source goes in its own folder. Nothing is executed from the downloaded files.
"""
import hashlib
import json
import pathlib
import sys
import time
import urllib.request

SOURCES = {
    "witvliet-nature2021": {
        "repo": "dwitvliet/nature2021",
        "commit": "0646af9d25896ae660f97d462eab2d67282f5625",
        "licence": "none stated in the repository",
        "files": [
            "README.md",
            "tables/connection_classifications.csv",
            "tables/_neurons.csv",
            "tables/synapse_list.csv",
            "tables/contact_matrices.xlsx",
            "tables/synapse_count_matrices.xlsx",
            "src/classify_edges.py",
            "src/data/neuron_info.py",
            "src/data/dataset_info.py",
            "src/data/data_manager.py",
        ]
        + [f"data/physical_contact/Dataset{i}_adjacency.csv" for i in (1, 2, 3, 4, 5, 6, 8)]
        + [f"data/physical_contact/Dataset{i}_volumes.csv" for i in (1, 2, 3, 4, 5, 6, 8)]
        + [f"data/nemanode/witvliet_2020_{i}.json" for i in range(1, 9)],
    },
    "cengen-connectivity-analysis": {
        "repo": "cengenproject/connectivity_analysis",
        "commit": "558d83285ae912d9599bee13991556bf8e5c245a",
        "licence": "MIT",
        "files": [
            "README.md",
            "LICENSE",
            "connectome_data/102820_nerve_ring_adjacency.csv",
            "connectome_data/102820_nerve_ring_adjacency_column_neurons.csv",
            "connectome_data/102820_nerve_ring_adjacency_row_neurons.csv",
            "connectome_data/102820_nerve_ring_connectome.csv",
            "connectome_data/102820_nerve_ring_connectome_column_neurons.csv",
            "connectome_data/102820_nerve_ring_connectome_row_neurons.csv",
            "gene_expr_data/031720_unthresholded_TPM_aggregate_expression.csv",
            "gene_expr_data/070120_Conn_matching_no_over_expression_averaged_neuron.csv",
            "gene_expr_data/Number_of_neurons_per_single_cell_class.csv",
            "gene_sets/cams.mat",
            "gene_sets/cehs.mat",
            "gene_sets/gpcrs.mat",
            "gene_sets/homeobox.mat",
            "gene_sets/innexins.mat",
            "gene_sets/nhrs.mat",
            "nerve_ring_analysis.m",
            "solvers/expression_test_neuron_partners_vs_adjacent.m",
            "solvers/expression_test_neuron_vs_neuron.m",
        ],
    },
}


def fetch(url, dest, limit=60_000_000):
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read(limit + 1)
    if len(data) > limit:
        raise RuntimeError(f"{url} is larger than {limit} bytes")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
    return len(data), hashlib.sha256(data).hexdigest()


def main(root):
    root = pathlib.Path(root)
    manifest = {"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "sources": {}}
    total = 0
    for name, src in SOURCES.items():
        entry = {"repo": src["repo"], "commit": src["commit"], "licence": src["licence"], "files": {}}
        for f in src["files"]:
            url = f"https://raw.githubusercontent.com/{src['repo']}/{src['commit']}/{f}"
            size, digest = fetch(url, root / name / f)
            entry["files"][f] = {"bytes": size, "sha256": digest}
            total += size
            time.sleep(0.15)
        manifest["sources"][name] = entry
        print(name, len(entry["files"]), "files")
    manifest["total_bytes"] = total
    (root / "MANIFEST.json").write_text(json.dumps(manifest, indent=1))
    print("total MB", round(total / 1e6, 2))


if __name__ == "__main__":
    main(sys.argv[1])
