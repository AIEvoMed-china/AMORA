import unittest

import pandas as pd

from Connect.function.gene_identifiers import (
    canonicalize_human_gene_identifiers,
    validate_human_gene_identifiers,
)
from Connect.function.matrix_io import validate_feature_identifiers


class GeneIdentifierTests(unittest.TestCase):
    def test_rejects_spreadsheet_date_like_gene_symbol(self):
        with self.assertRaisesRegex(ValueError, "spreadsheet-date-like"):
            validate_feature_identifiers(pd.Index(["TP53", "1-Mar"]), "GeneID")

    def test_rejects_missing_symbol_entrez_composite(self):
        with self.assertRaisesRegex(ValueError, "missing-symbol Entrez"):
            validate_human_gene_identifiers(["TP53", "?|100130426"])

    def test_canonicalizes_legacy_and_explicit_source_aliases(self):
        actual, audit = canonicalize_human_gene_identifiers(
            ["1-Mar", "MARCH10", "1-Dec", "?|26823", "TP53"],
            explicit_map={"1-Dec": "DELEC1"},
            missing_symbol_entrez_map={"?|26823": "RNU12-2P"},
        )
        self.assertEqual(
            actual.tolist(),
            ["MARCHF1", "MARCHF10", "DELEC1", "RNU12-2P", "TP53"],
        )
        self.assertEqual(int(audit["mapping_status"].ne("unchanged").sum()), 4)

    def test_drop_list_marks_identifier_missing_for_explicit_filtering(self):
        actual, audit = canonicalize_human_gene_identifiers(
            ["TP53", "?|317712"],
            drop_identifiers={"?|317712"},
        )
        self.assertEqual(actual.iloc[0], "TP53")
        self.assertTrue(pd.isna(actual.iloc[1]))
        self.assertEqual(
            audit.loc[1, "mapping_status"],
            "dropped_unresolvable_or_redundant",
        )


if __name__ == "__main__":
    unittest.main()
