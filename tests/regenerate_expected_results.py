"""Regenerate the expected preprocessing results in tests/test_data.

Run with `python -m tests.regenerate_expected_results` after an intended change of the preprocessing, and check the
differences with git before committing them. test_preprocessing.py::test_sites_match_the_fasta verifies every site
against the FASTA file independently of these files.
"""

from tests.conftest import DATASETS, result


def main() -> None:
    for name, dataset in DATASETS.items():
        if dataset.expected is None:
            continue
        for with_groups, suffix in ((True, "_with_groups"), (False, "")):
            if name == "gfap_extended" and not with_groups:
                continue
            mods, cleavages = result(name, with_groups).write_csv(
                dataset.expected / "result"
            )
            mods.replace(dataset.expected / f"expected_modifications{suffix}.csv")
            cleavages.replace(dataset.expected / f"expected_cleavages{suffix}.csv")
            print(f"Updated the expected results of {name}{suffix}")


if __name__ == "__main__":
    main()
