import os
import json
import tempfile
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PyQt5.QtWidgets import QApplication
import pandas as pd

from Connect.agent.headless import Gene2DiseaseHeadlessRunner
from Connect.page.MainWindow import GeneDiseaseApp


class AgentExplicitWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_explicit_analysis_tools_are_not_rewritten_as_task_collection(self):
        with tempfile.TemporaryDirectory() as root:
            with open(os.path.join(root, 'prompt.txt'), 'w', encoding='utf-8') as handle:
                handle.write('analysis instructions')
            self.window.ai_agent_runtime_input_files = [root]
            plan = {
                'steps': [{
                    'id': 'rna_da',
                    'tool': 'run_pvalue_analysis',
                    'args': {'file_path': os.path.join(root, 'rna.csv')},
                }]
            }

            normalized = self.window._normalize_ai_agent_plan_for_request(
                plan,
                '调用 run_pvalue_analysis 分析 rna.csv，然后调用 run_pathway_enrichment。',
            )

        tools = [step.get('tool') for step in normalized['steps']]
        self.assertIn('run_pvalue_analysis', tools)
        self.assertNotIn('inspect_task_collection', tools)
        self.assertNotIn('solve_task_collection', tools)

    def test_mixed_quoted_and_unquoted_paths_are_all_captured(self):
        with tempfile.TemporaryDirectory() as root:
            task_dir = os.path.join(root, 'bix-43-q1')
            os.makedirs(task_dir)
            gmt_file = os.path.join(root, 'GO_Biological_Process_2021.gmt')
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('term\tdescription\tGENE1\n')

            prompt = f'"{task_dir}"; use {gmt_file} for GSEA.'
            paths = self.window._extract_ai_agent_files_from_text(prompt)

        self.assertIn(os.path.normpath(task_dir), paths)
        self.assertIn(os.path.normpath(gmt_file), paths)

    def test_explicit_de_gsea_plan_uses_combination_group_and_custom_gmt(self):
        with tempfile.TemporaryDirectory() as root:
            task_dir = os.path.join(root, 'bix-43-q1')
            data_dir = os.path.join(task_dir, 'data')
            os.makedirs(data_dir)
            with open(os.path.join(task_dir, 'question.txt'), 'w', encoding='utf-8') as handle:
                handle.write('CBD/cisplatin combination versus DMSO GSEA')
            pd.DataFrame({
                'gene_id': ['ENSG1', 'ENSG2'],
                '3_1': [10, 20], '3_2': [11, 19], '3_3': [9, 21],
                '9_1': [30, 8], '9_2': [31, 9], '9_3': [29, 7],
            }).to_csv(os.path.join(data_dir, 'counts_raw_unfiltered.csv'), index=False)
            pd.DataFrame({
                'SampleID': ['3-1', '3-2', '3-3', '9-1', '9-2', '9-3'],
                'Group': ['DMSO'] * 3 + ['Cisplatin_IC50_CBD_IC50'] * 3,
            }).to_csv(os.path.join(data_dir, 'sample_layout.csv'), index=False)
            pd.DataFrame({
                'gene_id': ['ENSG1', 'ENSG2'], 'gene_name': ['GENE1', 'GENE2'],
            }).to_csv(os.path.join(data_dir, 'ensg_to_gene_name.tsv'), sep='\t', index=False)
            gmt_file = os.path.join(root, 'GO_Biological_Process_2021.gmt')
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('term\tdescription\tGENE1\n')
            question = (
                '完成 CBD/cisplatin combination 相对于 DMSO 的差异分析；然后使用 '
                f'{gmt_file}，调用 run_pathway_enrichment(method="gsea")。不要使用 Fisher。'
            )
            self.window.ai_agent_runtime_input_files = [
                task_dir,
                gmt_file,
            ]
            # The planner should no longer fall back to task-collection solving.
            self.assertTrue(self.window._ai_request_wants_explicit_de_gsea(question))
            plan = self.window._build_ai_auto_analysis_plan(question)
            tools = [step.get('tool') for step in plan.get('steps', [])]
            self.assertEqual(tools, [
                'understand_user_request', 'run_pvalue_analysis', 'run_pathway_enrichment'
            ])
            de_args = plan['steps'][1]['args']
            self.assertEqual(de_args['test_group'], 'Cisplatin_IC50_CBD_IC50')
            self.assertEqual(de_args['control_group'], 'DMSO')
            self.assertEqual(plan['steps'][2]['args']['gmt_file'], gmt_file)

    def test_multi_task_explicit_plan_keeps_each_task_independent(self):
        with tempfile.TemporaryDirectory() as root:
            dirs = []
            for task_name in ('bix-43-q2', 'bix-43-q5'):
                task_dir = os.path.join(root, task_name)
                data_dir = os.path.join(task_dir, 'data')
                os.makedirs(data_dir)
                with open(os.path.join(task_dir, 'question.txt'), 'w', encoding='utf-8') as handle:
                    handle.write('CBD/cisplatin combination versus DMSO')
                pd.DataFrame({'gene_id': ['ENSG1'], '3_1': [10], '9_1': [20]}).to_csv(
                    os.path.join(data_dir, 'counts_raw_unfiltered.csv'), index=False
                )
                pd.DataFrame({'SampleID': ['3-1', '9-1'], 'Group': ['DMSO', 'Cisplatin_IC50_CBD_IC50']}).to_csv(
                    os.path.join(data_dir, 'sample_layout.csv'), index=False
                )
                pd.DataFrame({'ENSG': ['ENSG1'], 'gene_name': ['GENE1']}).to_csv(
                    os.path.join(data_dir, 'ensg_to_gene_name.tsv'), sep='\t', index=False
                )
                dirs.append(task_dir)
            gmt_file = os.path.join(root, 'Reactome_2022.gmt')
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('TP53 Regulates Transcription Of Cell Cycle Genes R-HSA-6791312\t\tGENE1\n')
            self.window.ai_agent_runtime_input_files = [*dirs, gmt_file]
            question = f'分别处理两个任务，调用 run_pvalue_analysis 和 run_pathway_enrichment(method="ora")，使用 {gmt_file}；不要使用 Fisher 或 combine_differential_pvalues。'
            plan = self.window._build_ai_auto_analysis_plan(question)
            tools = [step.get('tool') for step in plan.get('steps', [])]
            self.assertEqual(tools, [
                'understand_user_request', 'run_pvalue_analysis', 'run_pathway_enrichment',
                'run_pvalue_analysis', 'run_pathway_enrichment',
            ])
            self.assertFalse(any(step.get('tool') == 'combine_differential_pvalues' for step in plan['steps']))

    def test_embedded_reactome_id_is_recognized(self):
        with tempfile.TemporaryDirectory() as root:
            gmt_file = os.path.join(root, 'Reactome_2022.gmt')
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('TP53 Regulates Transcription Of Cell Cycle Genes R-HSA-6791312\t\tTP53\n')
            gene_sets = self.window._ai_read_gmt_gene_sets(gmt_file)
        self.assertIn('R-HSA-6791312|TP53 Regulates Transcription Of Cell Cycle Genes', gene_sets)

    def test_named_step_result_resolves_for_scalar_and_list_arguments(self):
        state = {
            '_step_state_updates': {
                'rna_da': {'last_pvalue_result': 'rna_result.csv'},
                'protein_da': {'last_pvalue_result': 'protein_result.csv'},
            }
        }
        self.assertEqual(
            self.window._resolve_ai_agent_file_arg(
                'STEP_RESULT:rna_da:last_pvalue_result', state
            ),
            'rna_result.csv',
        )
        self.assertEqual(
            self.window._resolve_ai_agent_file_arg([
                'STEP_RESULT:rna_da:last_pvalue_result',
                'STEP_RESULT:protein_da:last_pvalue_result',
            ], state),
            ['rna_result.csv', 'protein_result.csv'],
        )

    def test_headless_path_validation_ignores_named_step_references(self):
        runner = Gene2DiseaseHeadlessRunner()
        plan = {
            'steps': [{
                'tool': 'run_pathway_enrichment',
                'args': {'file_path': 'STEP_RESULT:rna_da:last_pvalue_result'},
            }]
        }
        self.assertEqual(list(runner._iter_plan_file_args(plan)), [])

    def test_enrichment_figures_can_be_disabled_explicitly(self):
        self.assertEqual(
            self.window._ai_enrichment_plot_types({'generate_figures': False}),
            [],
        )

    def test_agent_ora_writes_empty_result_when_no_gene_passes_threshold(self):
        with tempfile.TemporaryDirectory() as root:
            result_file = os.path.join(root, 'de.csv')
            gmt_file = os.path.join(root, 'sets.gmt')
            pd.DataFrame({
                'gene': ['A', 'B', 'C'],
                'log2fc': [1.0, -1.0, 0.5],
                'padj': [0.8, 0.9, 0.7],
            }).to_csv(result_file, index=False)
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('00010 test\tcustom\tA\tB\n')

            result = self.window._ai_tool_run_pathway_enrichment({
                'file_path': result_file,
                'gmt_file': gmt_file,
                'method': 'ora',
                'input_role': 'full_de_result',
                'gene_col': 'gene',
                'rank_col': 'log2fc',
                'padj_col': 'padj',
                'padj_threshold': 0.05,
                'abs_log2fc_threshold': 0.0,
                'output_subdir': 'empty_ora',
            }, {
                'task_dir': root,
                '_check_cancelled': lambda: None,
            }, lambda *_args, **_kwargs: None)

            output_dir = os.path.join(root, 'empty_ora')
            all_results = pd.read_csv(os.path.join(output_dir, 'ora_all_results.csv'))
            with open(os.path.join(output_dir, 'pathway_enrichment_parameters.json'), encoding='utf-8') as handle:
                parameters = json.load(handle)

        self.assertTrue(all_results.empty)
        self.assertEqual(parameters['input_audit']['foreground_status'], 'empty_after_thresholds')
        self.assertEqual(parameters['input_audit']['foreground_counts'], {})
        self.assertIn('foregrounds: {}', result['message'])

    def test_agent_ora_can_select_raw_pvalue_instead_of_padj(self):
        with tempfile.TemporaryDirectory() as root:
            result_file = os.path.join(root, 'de.csv')
            gmt_file = os.path.join(root, 'sets.gmt')
            pd.DataFrame({
                'gene': ['A', 'B', 'C'],
                'log2fc': [0.2, -0.3, 0.1],
                'pvalue': [0.01, 0.2, 0.03],
                'padj': [0.4, 0.8, 0.5],
            }).to_csv(result_file, index=False)
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('test set\tcustom\tA\tB\tC\n')

            self.window._ai_tool_run_pathway_enrichment({
                'file_path': result_file,
                'gmt_file': gmt_file,
                'method': 'ora',
                'gene_col': 'gene',
                'log2fc_col': 'log2fc',
                'pvalue_col': 'pvalue',
                'padj_col': 'padj',
                'apply_gene_filter': True,
                'significance_type': 'pvalue',
                'significance_threshold': 0.05,
                'abs_log2fc_threshold': None,
                'direction': 'all',
                'min_size': 1,
                'fdr_threshold': 1.0,
                'generate_figures': False,
            }, {
                'task_dir': root,
                '_check_cancelled': lambda: None,
            }, lambda *_args, **_kwargs: None)

            with open(os.path.join(root, 'pathway_enrichment_parameters.json'), encoding='utf-8') as handle:
                parameters = json.load(handle)

        self.assertEqual(parameters['significance_col'], 'pvalue')
        self.assertEqual(parameters['input_audit']['foreground_counts'], {'all': 2})
        self.assertTrue(parameters['input_audit']['apply_gene_filter'])

    def test_agent_ora_can_use_all_rows_with_larger_custom_background(self):
        with tempfile.TemporaryDirectory() as root:
            result_file = os.path.join(root, 'foreground.csv')
            background_file = os.path.join(root, 'background.csv')
            gmt_file = os.path.join(root, 'sets.gmt')
            pd.DataFrame({
                'gene': ['A', 'B'],
                'log2fc': [0.2, -0.3],
            }).to_csv(result_file, index=False)
            pd.DataFrame({
                'gene': ['A', 'B', 'C', 'D', 'E'],
            }).to_csv(background_file, index=False)
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('test set\tcustom\tA\tC\tD\n')

            self.window._ai_tool_run_pathway_enrichment({
                'file_path': result_file,
                'gmt_file': gmt_file,
                'method': 'ora',
                'input_role': 'foreground_list',
                'gene_col': 'gene',
                'log2fc_col': 'log2fc',
                'apply_gene_filter': False,
                'direction': 'all',
                'background_file': background_file,
                'background_gene_col': 'gene',
                'min_size': 1,
                'fdr_threshold': 1.0,
                'generate_figures': False,
            }, {
                'task_dir': root,
                '_check_cancelled': lambda: None,
            }, lambda *_args, **_kwargs: None)

            with open(os.path.join(root, 'pathway_enrichment_parameters.json'), encoding='utf-8') as handle:
                parameters = json.load(handle)

        self.assertFalse(parameters['apply_gene_filter'])
        self.assertEqual(parameters['input_audit']['foreground_counts'], {'all': 2})
        self.assertEqual(parameters['input_audit']['background_genes'], 5)
        self.assertEqual(
            parameters['input_audit']['background_source'],
            'custom_background_for_unfiltered_foreground',
        )

    def test_kegg_compound_bulk_index_keeps_only_unambiguous_exact_aliases(self):
        self.window._kegg_rest_text = lambda *_args, **_kwargs: (
            'cpd:C00001\tWater; H2O\n'
            'cpd:C00002\tATP; Shared name\n'
            'cpd:C00003\tShared name\n'
        )

        index = self.window._kegg_compound_exact_name_index()

        self.assertEqual(index['water'], 'C00001')
        self.assertEqual(index['h2o'], 'C00001')
        self.assertEqual(index['atp'], 'C00002')
        self.assertNotIn('shared name', index)

    def test_agent_msea_saves_gsea_input_when_foreground_is_empty(self):
        with tempfile.TemporaryDirectory() as root:
            result_file = os.path.join(root, 'metabolome_de.csv')
            mapping_file = os.path.join(root, 'mapping.csv')
            gmt_file = os.path.join(root, 'metabolite.gmt')
            pd.DataFrame({
                'gene_name': ['assay::a', 'assay::b'],
                'log2fc': [1.5, -1.2],
                'padj': [0.8, 0.9],
            }).to_csv(result_file, index=False)
            pd.DataFrame({
                'source_id': ['assay::a', 'assay::b'],
                'canonical_id': ['C00001', 'C00002'],
                'mapping_type': ['metabolite', 'metabolite'],
            }).to_csv(mapping_file, index=False)
            with open(gmt_file, 'w', encoding='utf-8') as handle:
                handle.write('rno00010 test\tcustom\tC00001\tC00002\n')

            result = self.window._ai_tool_run_metabolite_msea({
                'file_path': result_file,
                'feature_col': 'gene_name',
                'log2fc_col': 'log2fc',
                'padj_col': 'padj',
                'mapping_file': mapping_file,
                'gmt_file': gmt_file,
                'auto_query_names': False,
                'min_size': 1,
                'output_subdir': 'empty_msea',
            }, {
                'task_dir': root,
                '_check_cancelled': lambda: None,
            }, lambda *_args, **_kwargs: None)

            output_dir = os.path.join(root, 'empty_msea')
            mapped = pd.read_csv(os.path.join(output_dir, 'metabolite_msea_mapped_statistics.csv'))
            empty_result = pd.read_csv(os.path.join(output_dir, 'msea_all_results.csv'))
            with open(os.path.join(output_dir, 'msea_parameters.json'), encoding='utf-8') as handle:
                parameters = json.load(handle)

        self.assertEqual(len(mapped), 2)
        self.assertTrue(empty_result.empty)
        self.assertEqual(parameters['audit']['status'], 'completed_no_foreground')
        self.assertIn('completed_no_foreground', result['message'])


if __name__ == '__main__':
    unittest.main()
