import os
from pathlib import Path
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PyQt5.QtWidgets import QApplication

from Connect.agent.task_understanding import understand_user_request
from Connect.page.MainWindow import GeneDiseaseApp


ROOT = Path(__file__).resolve().parents[2]
PROMPT_PATH = (
    ROOT
    / 'prepared_inputs'
    / 'rna_protein_spearman_proTrans'
    / 'G2D_AGENT_PROMPT_paper_sfig3.txt'
)


class RnaProteinSpearmanAgentRoutingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()
        self.prompt = PROMPT_PATH.read_text(encoding='utf-8-sig')
        self.input_paths = [
            str(
                ROOT
                / 'prepared_inputs'
                / 'rna_protein_spearman_proTrans'
                / filename
            )
            for filename in (
                'rna_wide_g2d_normalized.csv',
                'protein_wide_g2d_normalized.csv',
                'sample_metadata.csv',
            )
        ]
        self.window.ai_agent_file_paths = list(self.input_paths)

    def tearDown(self):
        self.window.close()

    def test_exact_sfig3_prompt_builds_only_dedicated_spearman_workflow(self):
        plan = self.window._build_ai_auto_analysis_plan(self.prompt)

        self.assertEqual(
            ['understand_user_request', 'run_rna_protein_spearman'],
            [step['tool'] for step in plan['steps']],
        )
        args = plan['steps'][1]['args']
        self.assertEqual('wide', args['input_format'])
        self.assertEqual(self.input_paths[0], args['rna_file'])
        self.assertEqual(self.input_paths[1], args['protein_file'])
        self.assertEqual(self.input_paths[2], args['metadata_file'])
        self.assertEqual('Tumor', args['group_a'])
        self.assertEqual('NAT', args['group_b'])
        self.assertFalse(args['paired_only'])
        self.assertEqual(0.5, args['max_missing_fraction'])
        self.assertEqual(10, args['min_pairs_sample'])
        self.assertEqual(5, args['min_pairs_gene'])
        self.assertEqual(0.01, args['fdr_threshold'])
        self.assertTrue(args['paper_sfig3_mode'])
        self.assertEqual('global_gene_median', args['samplewise_rna_centering'])
        self.assertEqual('global_gene_median', args['panel_b_rna_centering'])
        self.assertTrue(args['samplewise_group_missing_filter'])
        self.assertTrue(args['samplewise_missing_strict'])
        self.assertEqual(24, args['max_genes'])
        self.assertEqual(24, len(args['selected_genes']))
        self.assertEqual(['CDK1', 'STAT3', 'MKI67', 'HDAC8'], args['selected_genes'][:4])
        self.assertEqual(['PNG'.casefold(), 'PDF'.casefold(), 'SVG'.casefold()], args['export_formats'])
        self.assertEqual(300, args['dpi'])

    def test_multiline_selected_genes_and_paper_parameters_are_never_dropped(self):
        prompt = """
        请复现 Supplementary Figure S3A 和 S3B。
        paper_sfig3_mode=true
        samplewise_rna_centering=none
        panel_b_rna_centering=none
        samplewise_group_missing_filter=false
        samplewise_missing_strict=false
        fdr_threshold=0.1
        selected_genes=[
        CDK1,STAT3,MKI67,HDAC8,TP53,TOP2A,BRCA1,CCNB1,
        SRSF4,SRSF7,HNRNPU,KDM1A,
        PRKACA,NFKB1,TACC1,TPX2,
        CTNNB1,GSK3A,CSNK1A1,PPP2R2A,
        EP300,MCM2,MCM7,CREBBP
        ]
        """
        args = self.window._extract_ai_rna_protein_spearman_args(prompt)

        self.assertTrue(args['paper_sfig3_mode'])
        self.assertEqual(0.01, args['fdr_threshold'])
        self.assertEqual('global_gene_median', args['samplewise_rna_centering'])
        self.assertEqual('global_gene_median', args['panel_b_rna_centering'])
        self.assertTrue(args['samplewise_group_missing_filter'])
        self.assertTrue(args['samplewise_missing_strict'])
        self.assertEqual(24, len(args['selected_genes']))
        self.assertEqual(
            ['CDK1', 'STAT3', 'MKI67', 'HDAC8'],
            args['selected_genes'][:4],
        )
        self.assertEqual(['EP300', 'MCM2', 'MCM7', 'CREBBP'], args['selected_genes'][-4:])

    def test_wrong_multiomics_model_plan_is_deterministically_replaced(self):
        wrong_model_plan = {
            'summary': 'generic multi-omics integration',
            'steps': [
                {
                    'id': 'understand_request',
                    'tool': 'understand_user_request',
                    'args': {'user_request': self.prompt, 'input_files': 'ATTACHED_FILE'},
                },
                {
                    'id': 'integrate',
                    'tool': 'integrate_multiomics_results',
                    'args': {'file_path': 'ATTACHED_FILE'},
                },
            ],
        }

        normalized = self.window._normalize_ai_agent_plan_for_request(
            wrong_model_plan,
            self.prompt,
        )

        tools = [step['tool'] for step in normalized['steps']]
        self.assertEqual(
            ['understand_user_request', 'run_rna_protein_spearman'],
            tools,
        )
        self.assertNotIn('integrate_multiomics_results', tools)
        self.assertEqual(self.input_paths[0], normalized['steps'][1]['args']['rna_file'])
        self.assertEqual(self.input_paths[1], normalized['steps'][1]['args']['protein_file'])
        self.assertEqual(self.input_paths[2], normalized['steps'][1]['args']['metadata_file'])

    def test_preflight_binds_rna_protein_and_metadata_as_distinct_roles(self):
        understanding = understand_user_request(
            user_request=self.prompt,
            input_files=self.input_paths,
            include_content_profiles=False,
        )

        intent = understanding['intent_summary']
        self.assertEqual('rna_protein_spearman_correlation', intent['primary_intent'])
        self.assertEqual('run_rna_protein_spearman', intent['recommended_tools'][0])
        bindings = (
            understanding['source_resolution']['binding_manifest']['resolved_bindings']
        )
        by_role = {
            item['role']: os.path.normpath(item['resolved_path'])
            for item in bindings
        }
        self.assertEqual(os.path.normpath(self.input_paths[0]), by_role['rna_expression_matrix'])
        self.assertEqual(os.path.normpath(self.input_paths[1]), by_role['protein_expression_matrix'])
        self.assertEqual(os.path.normpath(self.input_paths[2]), by_role['metadata'])

    def test_system_prompt_and_chat_allowlist_include_spearman_tool(self):
        prompt = self.window._build_ai_agent_system_prompt()
        self.assertIn('run_rna_protein_spearman', prompt)
        self.assertIn('Do not substitute integrate_multiomics_results', prompt)

    def test_stale_spearman_preflight_does_not_hijack_a_later_request(self):
        self.window.ai_agent_preflight_understanding = {
            'intent_summary': {
                'raw_request': self.prompt,
                'primary_intent': 'rna_protein_spearman_correlation',
                'recommended_tools': ['run_rna_protein_spearman'],
            }
        }
        later_request = '整合三个差异结果表并生成多组学候选表'
        self.assertFalse(
            self.window._ai_request_wants_rna_protein_spearman(later_request)
        )
        self.assertTrue(
            self.window._ai_request_wants_multiomics_integration(later_request)
        )


if __name__ == '__main__':
    unittest.main()
