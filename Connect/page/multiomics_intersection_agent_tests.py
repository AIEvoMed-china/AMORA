import os
import tempfile
import unittest

import pandas as pd

from Connect.page.MainWindow import GeneDiseaseApp


class MultiomicsIntersectionAgentTests(unittest.TestCase):
    def test_verbose_request_excludes_output_directory_and_keeps_raw_p_gene_rule(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            for label in ('GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans'):
                raw_dir = os.path.join(tmpdir, label, 'Raw_Data_Analysis')
                pathway_dir = os.path.join(tmpdir, label, 'Pathway_Analysis')
                os.makedirs(raw_dir)
                os.makedirs(pathway_dir)
                filename = (
                    'significant_pvalue_results.csv'
                    if label == 'GSE10799' else 'pvalue_results.csv'
                )
                path = os.path.join(raw_dir, filename)
                pd.DataFrame({
                    'gene_name': ['G1'], 'pvalue': [0.01],
                    'padj': [0.20], 'log2fc': [1.0],
                }).to_csv(path, index=False)
                pd.DataFrame({
                    'Term': ['Cell cycle'], 'NES': [2.0],
                    'FDR q-val': [0.01], 'p-value': [0.001],
                }).to_csv(
                    os.path.join(pathway_dir, 'kegg_gsea_result_data.csv'), index=False
                )
                paths.append(path)
            old_output = os.path.join(tmpdir, '20260825_150457')
            os.makedirs(old_output)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: paths + [old_output]
            question = (
                '显著基因严格按原始 pvalue < 0.05 判断。'
                '优先自动读取每个数据集目录中的 '
                'Pathway_Analysis\\kegg_gsea_result_data.csv；'
                '通路显著性按FDR ≤ 0.05。'
                '绘制基因和通路聚类气泡矩阵，基因和通路分两个图。\n'
                f'输出到：\n{old_output}'
            )

            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}

            self.assertEqual(
                window._ai_filter_request_output_targets(paths + [old_output], question),
                paths,
            )
            self.assertEqual(
                window._extract_ai_agent_inline_params(question)['downstream_filter_col'],
                'pvalue',
            )
            self.assertEqual(
                by_id['integrate_gene_bubble']['args']['file_paths'], paths
            )
            self.assertEqual(
                by_id['integrate_gene_bubble']['args']['dataset_labels'],
                ['GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans'],
            )
            self.assertEqual(
                by_id['integrate_gene_bubble']['args']['significance_col'], 'pvalue'
            )
            self.assertEqual(
                by_id['integrate_gene_bubble']['args']['significance_operator'], '<'
            )
            self.assertFalse(any(
                step['tool'] == 'run_pathway_enrichment' for step in plan['steps']
            ))
            self.assertEqual(
                len(by_id['integrate_pathway_bubble']['args']['pathway_result_files']), 4
            )

    def test_agent_executor_exports_clustered_bubble_audit_tables(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_path = os.path.join(tmpdir, 'feature_members.csv')
            rows = []
            for gene in ('G1', 'G2', 'G3'):
                for index, dataset in enumerate(('A', 'B', 'C', 'D')):
                    rows.append({
                        'feature_name': gene,
                        'dataset_label': dataset,
                        'log2fc': (-1 if index % 2 else 1) * (index + 1),
                        'pvalue': (0.001, 0.02, 0.05, 0.20)[index],
                        'is_significant': index < 2,
                        'omics_type': 'transcriptome',
                    })
            pd.DataFrame(rows).to_csv(input_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._merge_ai_agent_args_with_user_params = lambda args: dict(args)
            window._prepare_ai_agent_table_input = lambda *args, **kwargs: (
                input_path, pd.read_csv(input_path), [input_path]
            )

            result = window._ai_tool_generate_visualization_plot(
                {
                    'plot_type': 'gene_clustered_bubble_matrix',
                    'file_path': input_path,
                    'dataset_order': ['A', 'B', 'C', 'D'],
                    'export_formats': ['png'],
                    'significance_operator': '<',
                    'significance_threshold': 0.05,
                },
                {'task_dir': tmpdir},
                lambda message: None,
            )

            basenames = {os.path.basename(path) for path in result['files']}
            self.assertIn('gene_clustered_bubble_matrix.png', basenames)
            self.assertIn('gene_clustered_bubble_matrix_long.csv', basenames)
            self.assertIn('gene_clustered_bubble_matrix_displayed_rows.csv', basenames)
            self.assertIn('gene_clustered_bubble_matrix_row_order.csv', basenames)
            self.assertIn('gene_clustered_bubble_matrix_effect_matrix.csv', basenames)
            self.assertIn('gene_clustered_bubble_matrix_render_manifest.csv', basenames)
            self.assertEqual(
                result['state_updates']['last_clustered_bubble_matrix_input'], input_path
            )

    def test_gene_and_pathway_screenshot_request_builds_two_clustered_bubble_figures(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            for label, filename in (
                ('GSE31210', 'pvalue_results.csv'),
                ('GSE10799', 'significant_pvalue_results.csv'),
                ('CPTAC_pro', 'pvalue_results.csv'),
                ('CPTAC_Trans', 'pvalue_results.csv'),
            ):
                folder = os.path.join(tmpdir, label, 'Raw_Data_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, filename)
                pd.DataFrame({
                    'gene_name': ['G1', 'G2', 'G3'],
                    'pvalue': [0.01, 0.05, 0.20],
                    'padj': [0.03, 0.10, 0.40],
                    'log2fc': [1.2, -0.8, 0.2],
                }).to_csv(path, index=False)
                paths.append(path)
                if filename.startswith('significant'):
                    pd.DataFrame({
                        'gene_name': ['G1', 'G2', 'G3'],
                        'pvalue': [0.01, 0.05, 0.20],
                        'padj': [0.03, 0.10, 0.40],
                        'log2fc': [1.2, -0.8, 0.2],
                    }).to_csv(os.path.join(folder, 'pvalue_results.csv'), index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(paths)
            question = (
                '按照截图风格展示四个组的基因和通路聚类气泡矩阵，基因和通路分两个图；'
                '显著基因按原始p<0.05，上调红色、下调蓝色，气泡大小表示显著性。'
            )

            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}
            plot_steps = [
                step for step in plan['steps']
                if step['tool'] == 'generate_visualization_plot'
            ]
            gsea_steps = [
                step for step in plan['steps']
                if step['tool'] == 'run_pathway_enrichment'
            ]

            self.assertEqual(len(plot_steps), 2)
            self.assertEqual(len(gsea_steps), 4)
            self.assertEqual(
                {step['args']['plot_type'] for step in plot_steps},
                {'gene_clustered_bubble_matrix', 'pathway_clustered_bubble_matrix'},
            )
            gene_args = by_id['render_gene_clustered_bubble']['args']
            self.assertEqual(gene_args['effect_col'], 'log2fc')
            self.assertEqual(gene_args['significance_col'], 'pvalue')
            self.assertEqual(gene_args['significance_operator'], '<')
            self.assertEqual(gene_args['dataset_order'], [
                'GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans',
            ])
            pathway_args = by_id['render_pathway_clustered_bubble']['args']
            self.assertEqual(pathway_args['effect_col'], 'NES')
            self.assertEqual(pathway_args['significance_col'], 'padj')
            self.assertTrue(pathway_args['file_path'].startswith('STEP_RESULT:'))
            self.assertEqual(len(by_id['integrate_pathway_bubble']['args']['pathway_result_files']), 4)
            self.assertTrue(all(
                ref.startswith('STEP_RESULT:gsea_pathways_')
                for ref in by_id['integrate_pathway_bubble']['args']['pathway_result_files']
            ))
            filtered_gsea = by_id['gsea_pathways_2']['args']
            self.assertTrue(filtered_gsea['full_de_file'].endswith('pvalue_results.csv'))
            self.assertNotIn('integrate_gene_bubble', gsea_steps[0].get('depends_on', []))

    def test_direct_kegg_files_build_pathway_upset_and_bubble_plan(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            labels = ['GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans']
            for label in labels:
                folder = os.path.join(tmpdir, label, 'Pathway_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, 'kegg_gsea_result_data.csv')
                pd.DataFrame({
                    'Term': ['hsa00010 Glycolysis'], 'NES': [1.5],
                    'p-value': [0.01], 'FDR q-val': [0.02],
                }).to_csv(path, index=False)
                paths.append(path)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(paths)
            question = (
                '仅使用这四个KEGG GSEA通路结果文件，不使用基因差异表，'
                '按FDR<=0.05生成通路UpSet图'
                '、独立的通路行聚类热图和pathway_clustered_bubble_matrix气泡热图。'
            )

            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}
            integrate = by_id['integrate_direct_kegg_pathways']['args']
            self.assertEqual(integrate['file_paths'], paths)
            self.assertEqual(integrate['pathway_result_files'], paths)
            self.assertEqual(integrate['pathway_dataset_labels'], labels)
            self.assertEqual(integrate['pvalue_threshold'], 0.05)
            self.assertEqual(integrate['significance_operator'], '<=')
            upset = by_id['render_direct_kegg_pathway_upset']['args']
            self.assertEqual(upset['plot_type'], 'pathway_overlap_upset')
            self.assertIn('last_multiomics_pathway_overlap_intersections', upset['file_path'])
            self.assertIn('last_multiomics_pathway_set_sizes', upset['secondary_file'])
            heatmap = by_id['render_direct_kegg_pathway_heatmap']['args']
            self.assertEqual(heatmap['plot_type'], 'multiomics_evidence_heatmap')
            self.assertEqual(heatmap['value_suffix'], '_NES')
            self.assertEqual(heatmap['dataset_order'], labels)
            bubble = by_id['render_direct_kegg_pathway_bubble']['args']
            self.assertEqual(bubble['dataset_order'], labels)
            self.assertEqual(bubble['effect_col'], 'NES')
            self.assertEqual(bubble['significance_col'], 'padj')

    def test_pasted_kegg_paths_without_attachments_override_gene_route(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            labels = ['CPTAC_Trans', 'GSE50081', 'GSE31210']
            for label in labels:
                folder = os.path.join(tmpdir, label, 'Pathway_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, 'kegg_gsea_result_data.csv')
                pd.DataFrame({
                    'Pathway ID': ['04110'],
                    'Term': ['Cell cycle'],
                    'NES': [2.0],
                    'FDR': [0.01],
                    'FDR q-val': [0.01],
                }).to_csv(path, index=False)
                paths.append(path)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: []
            question = (
                '请仅使用以下3份已经生成的 KEGG GSEA 通路结果文件进行分析，'
                '不要重新进行KEGG富集，不要读取差异基因文件：\n'
                + '\n'.join(paths)
                + '\n显著通路严格定义为 FDR < 0.05，不得使用 raw pvalue。'
                '生成UpSet图、行聚类热图和聚类气泡矩阵。'
                'intersection_min_datasets=2。'
                '另存三组严格共同显著通路表。'
            )

            self.assertTrue(
                window._ai_request_wants_direct_kegg_pathway_workflow(question)
            )
            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}
            integrate = by_id['integrate_direct_kegg_pathways']['args']
            self.assertEqual(integrate['file_paths'], paths)
            self.assertEqual(integrate['dataset_labels'], labels)
            self.assertEqual(integrate['significance_operator'], '<')
            self.assertEqual(integrate['intersection_mode'], 'at_least_k')
            self.assertEqual(integrate['intersection_min_datasets'], 2)
            self.assertIn('render_direct_kegg_pathway_upset', by_id)
            self.assertIn('render_direct_kegg_pathway_heatmap', by_id)
            self.assertIn('render_direct_kegg_pathway_bubble', by_id)
            self.assertFalse(
                by_id['render_direct_kegg_pathway_bubble']['args']['show_annotation']
            )

            exact_followup = (
                '请执行“直接KEGG GSEA通路交集分析”，只读取以下3份已有结果，'
                '不重新进行富集分析，不进入显著基因分析流程：\n'
                + '\n'.join(paths)
                + '\ndataset_labels=CPTAC_Trans,GSE50081,GSE31210\n'
                'pathway_col=Term\npathway_id_col=Pathway ID\n'
                'effect_col=NES\nsignificance_col=FDR\n'
                'significance_operator=<\nsignificance_threshold=0.05\n'
                'intersection_min_datasets=2\npathway_top_n=1000\n'
                '分别生成 pathway_overlap_upset、multiomics_evidence_heatmap、'
                'pathway_clustered_bubble_matrix。'
            )
            exact_plan = window._build_ai_auto_analysis_plan(exact_followup)
            exact_ids = {step['id'] for step in exact_plan['steps']}
            self.assertTrue({
                'integrate_direct_kegg_pathways',
                'render_direct_kegg_pathway_upset',
                'render_direct_kegg_pathway_heatmap',
                'render_direct_kegg_pathway_bubble',
            }.issubset(exact_ids))

    def test_direct_kegg_plan_executes_all_three_plot_types(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            labels = ['CPTAC_Trans', 'GSE50081', 'GSE31210']
            pathway_rows = {
                'CPTAC_Trans': [0.01, 0.01, 0.01, 0.20],
                'GSE50081': [0.01, 0.01, 0.20, 0.01],
                'GSE31210': [0.01, 0.20, 0.01, 0.01],
            }
            for dataset_index, label in enumerate(labels):
                folder = os.path.join(tmpdir, label, 'Pathway_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, 'kegg_gsea_result_data.csv')
                pd.DataFrame({
                    'Pathway ID': ['04110', '03030', '03040', '04020'],
                    'Term': ['Cell cycle', 'DNA replication', 'Spliceosome',
                             'Calcium signaling pathway'],
                    'NES': [2.5, 1.8 - dataset_index, -1.6,
                            -2.0 + dataset_index],
                    'FDR': pathway_rows[label],
                    'FDR q-val': pathway_rows[label],
                }).to_csv(path, index=False)
                paths.append(path)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: []
            window._merge_ai_agent_args_with_user_params = lambda args: dict(args)

            def resolve_file_arg(value, state):
                if isinstance(value, (list, tuple)):
                    return [resolve_file_arg(item, state) for item in value]
                if isinstance(value, str) and value.startswith('STEP_RESULT:'):
                    _, step_id, state_key = value.split(':', 2)
                    return state['_step_state_updates'][step_id][state_key]
                return value

            window._resolve_ai_agent_file_arg = resolve_file_arg
            question = (
                '仅使用以下KEGG GSEA通路结果文件，不读取差异基因文件：\n'
                + '\n'.join(paths)
                + '\nFDR < 0.05；intersection_min_datasets=2；'
                '生成UpSet图、行聚类热图、聚类气泡矩阵。'
            )
            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}
            state = {'task_dir': os.path.join(tmpdir, 'agent_output')}
            os.makedirs(state['task_dir'])

            integration = window._ai_tool_integrate_multiomics_results(
                by_id['integrate_direct_kegg_pathways']['args'], state,
                lambda message: None,
            )
            state.update(integration['state_updates'])
            state['_step_state_updates'] = {
                'integrate_direct_kegg_pathways': integration['state_updates']
            }

            for step_id in (
                'render_direct_kegg_pathway_upset',
                'render_direct_kegg_pathway_heatmap',
                'render_direct_kegg_pathway_bubble',
            ):
                result = window._ai_tool_generate_visualization_plot(
                    by_id[step_id]['args'], state, lambda message: None,
                )
                image_extensions = {
                    os.path.splitext(path)[1].lower() for path in result['files']
                }
                self.assertTrue({'.png', '.pdf', '.svg'}.issubset(image_extensions))

    def test_upset_set_reader_loads_only_element_and_filter_columns(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, 'wide.csv')
            pd.DataFrame({
                'gene_name': ['G1', 'G2'],
                'pvalue': [0.01, 0.20],
                **{f'sample_{index}': [index, index + 1] for index in range(25)},
            }).to_csv(path, index=False)
            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._read_ai_agent_table = lambda *args, **kwargs: (_ for _ in ()).throw(
                AssertionError('wide-table fallback should not be used')
            )

            loaded = window._read_ai_agent_set_source_table(
                path,
                {'element_col': 'gene_name'},
                [{'column': 'pvalue', 'operator': '<', 'value': 0.05}],
                'gene_name',
            )

            self.assertEqual(set(loaded.columns), {'gene_name', 'pvalue'})

    def test_exact_chinese_request_builds_upset_and_raw_p_direction_workflow(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            for label, filename in (
                ('GSE31210', 'pvalue_results.csv'),
                ('GSE10799', 'significant_pvalue_results.csv'),
                ('CPTAC_pro', 'pvalue_results.csv'),
                ('CPTAC_Trans', 'pvalue_results.csv'),
            ):
                folder = os.path.join(tmpdir, label, 'Raw_Data_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, filename)
                pd.DataFrame({
                    'gene_name': ['G1'],
                    'pvalue': [0.01],
                    'padj': [0.20],
                    'log2fc': [1.0],
                }).to_csv(path, index=False)
                paths.append(path)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(paths)
            question = (
                '对于这四组的结果，找到显著基因p<0.05，做upset图交集，'
                '与热图展示上下调情况'
            )

            plan = window._build_ai_auto_analysis_plan(question)

            by_tool = {step['tool']: step for step in plan['steps']}
            self.assertIn('integrate_multiomics_results', by_tool)
            self.assertIn('generate_visualization_plot', by_tool)
            integrate_args = by_tool['integrate_multiomics_results']['args']
            self.assertEqual(integrate_args['dataset_labels'], [
                'GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans',
            ])
            self.assertEqual(integrate_args['significance_col'], 'pvalue')
            self.assertEqual(integrate_args['significance_operator'], '<')
            self.assertEqual(integrate_args['pvalue_threshold'], 0.05)
            self.assertEqual(integrate_args['intersection_mode'], 'at_least_k')
            self.assertEqual(integrate_args['intersection_min_datasets'], 2)
            upset_args = by_tool['generate_visualization_plot']['args']
            self.assertEqual(upset_args['plot_type'], 'upset')
            self.assertEqual(len(upset_args['set_definitions']), 4)
            for definition in upset_args['set_definitions']:
                self.assertEqual(definition['element_col'], 'gene_name')
                self.assertEqual(definition['filters'], [{
                    'column': 'pvalue', 'operator': '<', 'value': 0.05,
                }])

    def test_three_dataset_common_fdr_request_builds_all_requested_figures(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            labels = ['CPTAC_Trans', 'GSE50081', 'GSE31210']
            for label in labels:
                folder = os.path.join(tmpdir, label, 'Raw_Data_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, 'pvalue_results.csv')
                pd.DataFrame({
                    'gene_name': ['G1', 'G2'],
                    'pvalue': [0.20, 0.001],
                    'padj': [0.01, 0.20],
                    'log2fc': [1.2, -0.8],
                }).to_csv(path, index=False)
                paths.append(path)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(paths)
            question = (
                '三组共同显著基因严格按照FDR < 0.05判断，生成UpSet图、'
                '共同显著基因行聚类热图和gene_clustered_bubble_matrix，展示全部显著基因。'
                '禁止运行GSEA、KEGG富集或通路气泡图；这三组都是转录组。'
            )

            self.assertFalse(
                window._ai_request_wants_gene_pathway_clustered_bubble_pair(question)
            )
            plan = window._build_ai_auto_analysis_plan(question)
            by_id = {step['id']: step for step in plan['steps']}
            tools = [step['tool'] for step in plan['steps']]

            self.assertNotIn('auto_analyze_dataset', tools)
            integrate = by_id['integrate_intersection_direction']['args']
            self.assertEqual(integrate['file_paths'], paths)
            self.assertEqual(integrate['dataset_labels'], labels)
            self.assertEqual(integrate['significance_col'], 'padj')
            self.assertEqual(integrate['significance_operator'], '<')
            self.assertEqual(integrate['intersection_mode'], 'all')
            self.assertEqual(integrate['omics_types'], ['transcriptome'] * 3)
            self.assertFalse(integrate['generate_figures'])
            heatmap = by_id['render_intersection_row_clustered_heatmap']['args']
            self.assertEqual(heatmap['plot_type'], 'multiomics_evidence_heatmap')
            self.assertTrue(heatmap['cluster_rows'])
            self.assertEqual(heatmap['dataset_order'], labels)
            self.assertEqual(heatmap['top_n'], 10000)
            self.assertFalse(heatmap['show_row_labels'])
            self.assertEqual(heatmap['cell_linewidth'], 0.0)
            bubble = by_id['render_intersection_gene_clustered_bubble']['args']
            self.assertEqual(bubble['plot_type'], 'gene_clustered_bubble_matrix')
            self.assertEqual(bubble['significance_col'], 'padj')
            self.assertEqual(bubble['selection_strategy'], 'mean_abs_effect')
            self.assertFalse(bubble['show_annotation'])
            self.assertIn('FDR', bubble['title'])
            upset = by_id['generate_significant_gene_upset']['args']
            self.assertTrue(all(
                definition['filters'] == [{
                    'column': 'padj', 'operator': '<', 'value': 0.05,
                }]
                for definition in upset['set_definitions']
            ))

    def test_all_group_wording_switches_heatmap_to_strict_intersection(self):
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        window._get_ai_agent_input_files = lambda: [
            os.path.join('C:\\data', name, 'Raw_Data_Analysis', 'pvalue_results.csv')
            for name in ('A', 'B', 'C', 'D')
        ]

        plan = window._build_ai_dataset_intersection_plan(
            '按pvalue<0.05绘制UpSet交集和热图，只保留四组共同的交集基因'
        )

        integrate = next(
            step for step in plan['steps']
            if step['tool'] == 'integrate_multiomics_results'
        )
        self.assertEqual(integrate['args']['intersection_mode'], 'all')
        self.assertNotIn('intersection_min_datasets', integrate['args'])
        self.assertNotIn('omics_types', integrate['args'])

    def test_upset_show_all_does_not_override_explicit_top_60_gene_rows(self):
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        window._get_ai_agent_input_files = lambda: [
            os.path.join('C:\\data', name, 'Raw_Data_Analysis', 'pvalue_results.csv')
            for name in ('CPTAC_Trans', 'GSE50081', 'GSE31210')
        ]
        plan = window._build_ai_dataset_intersection_plan(
            '三组共同显著基因按FDR<0.05。UpSet图展示全部共同及特异精确组合；'
            '行聚类热图展示mean(abs(log2fc))最高的前60个共同基因；'
            'gene_clustered_bubble_matrix必须使用与热图相同的60个基因。'
        )
        by_id = {step['id']: step for step in plan['steps']}
        self.assertEqual(
            by_id['render_intersection_row_clustered_heatmap']['args']['top_n'], 60
        )
        self.assertEqual(
            by_id['render_intersection_gene_clustered_bubble']['args']['top_n'], 60
        )

    def test_explicit_dense_heatmap_rendering_parameters_are_preserved(self):
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        window._get_ai_agent_input_files = lambda: [
            os.path.join('C:\\data', name, 'Raw_Data_Analysis', 'pvalue_results.csv')
            for name in ('GSE31210', 'GSE50081', 'CPTAC')
        ]
        plan = window._build_ai_dataset_intersection_plan(
            '三组共同显著基因行聚类热图，top_n=10000，'
            'show_row_labels=false，cell_linewidth=0。'
        )
        by_id = {step['id']: step for step in plan['steps']}
        heatmap = by_id['render_intersection_row_clustered_heatmap']['args']
        self.assertEqual(heatmap['top_n'], 10000)
        self.assertFalse(heatmap['show_row_labels'])
        self.assertEqual(heatmap['cell_linewidth'], 0.0)

    def test_common_omics_type_is_only_locked_when_explicitly_declared(self):
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        self.assertEqual(
            window._ai_explicit_common_omics_type('这是这次是转录组，三组共同分析'),
            'transcriptome',
        )
        self.assertEqual(
            window._ai_explicit_common_omics_type('三个数据集做共同基因热图'),
            '',
        )

    def test_standard_figure_bundle_uses_strict_matrix_without_union_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates_path = os.path.join(tmpdir, 'candidates.csv')
            ranked_path = os.path.join(tmpdir, 'ranked_matrix.csv')
            strict_path = os.path.join(tmpdir, 'strict_matrix.csv')
            pd.DataFrame({
                'representative_feature': ['UNION_ONLY'],
                'combined_rank_score': [10.0],
            }).to_csv(candidates_path, index=False)
            pd.DataFrame({
                'representative_feature': ['UNION_ONLY'],
                'RNA_log2fc': [1.0],
            }).to_csv(ranked_path, index=False)
            pd.DataFrame({
                'representative_feature': ['STRICT_SHARED'],
                'intersection_mode': ['all'],
                'dataset_support_count': [2],
                'RNA_log2fc': [1.0],
                'Protein_log2fc': [-1.0],
            }).to_csv(strict_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._ai_bool = lambda value, default=False: bool(value if value is not None else default)
            plotted = []

            def capture_plot(args, state, log):
                plotted.append(dict(args))
                return {'files': [], 'state_updates': {'last_plot_files': []}}

            window._ai_tool_generate_visualization_plot = capture_plot
            window._ai_generate_multiomics_figure_bundle(
                {
                    'integrated_candidates': candidates_path,
                    'evidence_matrix': ranked_path,
                    'intersection_evidence_matrix': strict_path,
                },
                {'task_dir': tmpdir},
                lambda message: None,
                args={
                    'intersection_mode': 'all',
                    'generate_figures': True,
                    'multiomics_figure_formats': ['png'],
                },
            )

            heatmap_calls = [
                item for item in plotted
                if item.get('plot_type') == 'multiomics_evidence_heatmap'
            ]
            self.assertEqual(len(heatmap_calls), 1)
            self.assertEqual(heatmap_calls[0]['file_path'], strict_path)
            self.assertNotEqual(heatmap_calls[0]['file_path'], ranked_path)

    def test_agent_routes_strict_intersection_matrix_to_followup_heatmap_state(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            first_path = os.path.join(tmpdir, 'rna_a.csv')
            second_path = os.path.join(tmpdir, 'rna_b.csv')
            pd.DataFrame({
                'gene_name': ['G1', 'G2'],
                'log2fc': [1.4, 1.8],
                'padj': [0.01, 0.02],
            }).to_csv(first_path, index=False)
            pd.DataFrame({
                'gene_name': ['G1', 'G3'],
                'log2fc': [-1.2, -1.6],
                'padj': [0.03, 0.01],
            }).to_csv(second_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._merge_ai_agent_args_with_user_params = lambda args: dict(args)
            window._resolve_ai_agent_file_arg = lambda value, state: value
            window._normalize_ai_agent_file_list = lambda value: (
                list(value) if isinstance(value, (list, tuple)) else [value] if value else []
            )
            window._create_ai_agent_task_dir = lambda: tmpdir
            window._safe_ai_filename = lambda value: str(value)
            window._ai_generate_multiomics_figure_bundle = (
                lambda files, state, log, args=None: ([], [], '', [])
            )

            result = window._ai_tool_integrate_multiomics_results(
                {
                    'file_paths': [first_path, second_path],
                    'omics_types': ['transcriptome', 'transcriptome'],
                    'dataset_labels': ['Treatment A', 'Treatment B'],
                    'intersection_mode': 'all',
                    'intersection_basis': 'significant',
                    'generate_figures': False,
                    'prefix': 'strict_agent_test',
                },
                {'task_dir': tmpdir},
                lambda message: None,
            )

            state = result['state_updates']
            strict_matrix = state['last_multiomics_intersection_evidence_matrix']
            self.assertEqual(state['last_multiomics_evidence_matrix'], strict_matrix)
            self.assertTrue(os.path.isfile(strict_matrix))
            matrix = pd.read_csv(strict_matrix)
            self.assertEqual(matrix['feature_key'].tolist(), ['G1'])
            self.assertIn('Treatment A_log2fc', matrix.columns)
            self.assertIn('Treatment B_log2fc', matrix.columns)
            self.assertIn('selected 1 feature', result['message'])

    def test_empty_strict_intersection_does_not_fall_back_to_ranked_union(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            first_path = os.path.join(tmpdir, 'first.csv')
            second_path = os.path.join(tmpdir, 'second.csv')
            pd.DataFrame({
                'gene_name': ['ONLY_A'], 'log2fc': [1.5], 'padj': [0.01]
            }).to_csv(first_path, index=False)
            pd.DataFrame({
                'gene_name': ['ONLY_B'], 'log2fc': [-1.5], 'padj': [0.01]
            }).to_csv(second_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._merge_ai_agent_args_with_user_params = lambda args: dict(args)
            window._resolve_ai_agent_file_arg = lambda value, state: value
            window._normalize_ai_agent_file_list = lambda value: (
                list(value) if isinstance(value, (list, tuple)) else [value] if value else []
            )
            window._create_ai_agent_task_dir = lambda: tmpdir
            window._safe_ai_filename = lambda value: str(value)
            window._ai_generate_multiomics_figure_bundle = (
                lambda files, state, log, args=None: ([], [], '', [])
            )

            result = window._ai_tool_integrate_multiomics_results(
                {
                    'file_paths': [first_path, second_path],
                    'dataset_labels': ['A', 'B'],
                    'intersection_mode': 'all',
                    'intersection_basis': 'candidate',
                    'generate_figures': False,
                    'prefix': 'empty_strict_agent_test',
                },
                {'task_dir': tmpdir},
                lambda message: None,
            )

            strict_path = result['state_updates']['last_multiomics_evidence_matrix']
            ranked_path = result['state_updates']['last_multiomics_ranked_evidence_matrix']
            self.assertNotEqual(strict_path, ranked_path)
            self.assertTrue(pd.read_csv(strict_path).empty)
            self.assertFalse(pd.read_csv(ranked_path).empty)

    def test_empty_requested_heatmap_is_reported_as_unmet_not_generated(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            candidates_path = os.path.join(tmpdir, 'candidates.csv')
            strict_path = os.path.join(tmpdir, 'strict.csv')
            pd.DataFrame({
                'representative_feature': ['G1'], 'combined_rank_score': [1.0],
            }).to_csv(candidates_path, index=False)
            pd.DataFrame(columns=[
                'feature_key', 'intersection_mode', 'dataset_support_count',
                'A_log2fc', 'B_log2fc',
            ]).to_csv(strict_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._ai_bool = lambda value, default=False: bool(
                value if value is not None else default
            )
            window._ai_tool_generate_visualization_plot = lambda args, state, log: {
                'files': [], 'state_updates': {'last_plot_files': []},
            }

            _, _, manifest_path, failures = window._ai_generate_multiomics_figure_bundle(
                {
                    'integrated_candidates': candidates_path,
                    'intersection_evidence_matrix': strict_path,
                },
                {'task_dir': tmpdir},
                lambda message: None,
                args={'intersection_mode': 'all', 'generate_figures': True},
            )

            heatmap_failure = next(
                item for item in failures
                if item['plot_type'] == 'multiomics_evidence_heatmap'
            )
            self.assertEqual(heatmap_failure['status'], 'no_intersection')
            manifest = pd.read_csv(manifest_path)
            heatmap_row = manifest[
                manifest['plot_type'] == 'multiomics_evidence_heatmap'
            ].iloc[0]
            self.assertEqual(heatmap_row['status'], 'no_intersection')


if __name__ == '__main__':
    unittest.main()
