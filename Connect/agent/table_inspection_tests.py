from __future__ import annotations

import tempfile
import unittest
import uuid
from pathlib import Path

from Connect.agent.table_inspection import (
    _frame_from_grid,
    clear_tabular_profile_cache,
    inspect_tabular_file,
    read_tabular_tables,
)


class TabularInputRecoveryTests(unittest.TestCase):
    def test_text_payload_with_xls_suffix_is_content_sniffed(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "incorrectly_named.xls"
            path.write_text("GeneSymbol\tS1\tS2\nA1BG\t1\t2\nA2M\t3\t4\n", encoding="utf-8")
            table = read_tabular_tables(path)[0]

        self.assertTrue(table["detected_from_content"])
        self.assertEqual(table["delimiter"], "\t")
        self.assertEqual(table["dataframe"].columns.tolist(), ["GeneSymbol", "S1", "S2"])
        self.assertEqual(table["dataframe"].shape, (2, 3))

    def test_hidden_header_row_wins_over_sparse_group_label(self):
        frame, notes, header_index = _frame_from_grid([
            ["Control", "", "", "Treatment", ""],
            [None, None, None, None, None],
            ["GeneID", "Control_1", "Control_2", "Treatment_1", "Treatment_2"],
            ["A1BG", 1, 2, 3, 4],
        ])

        self.assertEqual(header_index, 2)
        self.assertEqual(notes[0], "Control | Treatment")
        self.assertEqual(frame.columns.tolist(), [
            "GeneID", "Control_1", "Control_2", "Treatment_1", "Treatment_2",
        ])

    def test_delimited_reader_can_bound_rows_and_columns(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wide.csv"
            path.write_text(
                "id,a,b,c,d\nr1,1,2,3,4\nr2,5,6,7,8\nr3,9,10,11,12\n",
                encoding="utf-8",
            )
            table = read_tabular_tables(path, max_rows=2, max_columns=3)[0]

        self.assertEqual(table["dataframe"].shape, (2, 3))
        self.assertEqual(table["source_column_count"], 5)
        self.assertTrue(table["rows_bounded"])
        self.assertTrue(table["columns_bounded"])

    def test_content_profile_cache_reuses_identical_files_across_paths_and_process_boundary(self):
        with tempfile.TemporaryDirectory() as temp:
            token = uuid.uuid4().hex
            first = Path(temp) / "question_1.csv"
            second = Path(temp) / "question_2.csv"
            payload = f"gene,value\n{token},1\n"
            first.write_text(payload, encoding="utf-8")
            second.write_text(payload, encoding="utf-8")
            clear_tabular_profile_cache()
            initial = inspect_tabular_file(first)
            memory_reuse = inspect_tabular_file(second)
            clear_tabular_profile_cache()
            disk_reuse = inspect_tabular_file(second)

        self.assertEqual(initial["profile_cache"], "miss")
        self.assertEqual(memory_reuse["profile_cache"], "hit")
        self.assertEqual(disk_reuse["profile_cache"], "disk_hit")
        self.assertEqual(disk_reuse["file_name"], "question_2.csv")


if __name__ == "__main__":
    unittest.main()
