import json
import os
from pathlib import Path
import tempfile
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


ROOT = Path(__file__).resolve().parents[2]
BUNDLE = ROOT / 'G2D_selected_figure_reproduction_Arial_20260824'


class G2dPublicationAgentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cls.window = GeneDiseaseApp()
        cls.specs = {
            'multiomics_pathway_state_marker_matrix': (
                '01_partial_rat_paper/01_figure2c_node_bh/data/g2d_native_bh_liver_markers.csv',
                '01_partial_rat_paper/01_figure2c_node_bh/data/paper_figure2c_selected_pathways.csv',
            ),
            'multiomics_state_trajectory': ('01_partial_rat_paper/02_figure6a_all_assay/data/g2d_liver_mitocarta_state_wide.csv', None),
            'protein_acetylation_logfc_scatter_male': ('01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6b_male_paired_sites.csv', None),
            'protein_acetylation_logfc_scatter_female': ('01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6c_female_paired_sites.csv', None),
            'protein_acetylation_logfc_scatter_sex_panels': (
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6b_male_paired_sites.csv',
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6c_female_paired_sites.csv',
            ),
            'sirt3_sirt4_timecourse_with_significance': ('01_partial_rat_paper/04_figure6e_sirt3_sirt4/data/figure6e_sirt3_sirt4_summary.csv', None),
            'nad_nadh_ratio_timecourse': ('01_partial_rat_paper/05_supplement_figure7d/data/figure7d_summary_mean_sd.csv', None),
            'common_direction_metabolome_transcriptome_scatter': ('01_partial_rat_paper/06_pathway_scatter_common_direction/data/metabolome_vs_transcriptome_displayed_common_direction_points.csv', None),
            'common_direction_proteome_acetylome_scatter': ('01_partial_rat_paper/06_pathway_scatter_common_direction/data/proteome_vs_acetylome_displayed_common_direction_points.csv', None),
            'ptmsea_enrichment_bubble_matrix': ('02_nature_full_paper/01_figure3b/data/figure3b_independently_recomputed_ptmsea_values.csv.gz', None),
            'multi_tissue_differential_gene_upset': ('02_nature_full_paper/02_figure2a/data/figure2_independent_intersection_counts.csv', None),
            'assay_tissue_differential_analyte_matrix': ('02_nature_full_paper/03_figure1c/data/figure1c_recomputed_populated_cells.csv', None),
        }

    @classmethod
    def tearDownClass(cls):
        cls.window.close()

    def test_agent_dispatch_renders_all_real_publication_tables_and_records_inputs(self):
        with tempfile.TemporaryDirectory(prefix='g2d_publication_agent_') as task_dir:
            for plot_type, (primary_rel, secondary_rel) in self.specs.items():
                with self.subTest(plot_type=plot_type):
                    primary = str(BUNDLE / primary_rel)
                    args = {
                        'file_path': primary,
                        'plot_type': plot_type,
                        'export_formats': ['png', 'pdf', 'svg'],
                        'dpi': 120,
                    }
                    secondary = str(BUNDLE / secondary_rel) if secondary_rel else None
                    if secondary:
                        args['secondary_file'] = secondary
                    result = self.window._ai_tool_generate_visualization_plot(
                        args,
                        {'task_dir': task_dir},
                        lambda _message: None,
                    )
                    image_paths = [
                        os.path.join(task_dir, f'{plot_type}.{extension}')
                        for extension in ('png', 'pdf', 'svg')
                    ]
                    params_path = os.path.join(task_dir, f'{plot_type}_plot_parameters.json')
                    for image_path in image_paths:
                        self.assertTrue(os.path.isfile(image_path))
                        self.assertGreater(os.path.getsize(image_path), 1000)
                    self.assertEqual(image_paths, result['state_updates']['last_plot_files'])
                    with open(image_paths[-1], 'r', encoding='utf-8') as handle:
                        self.assertIn('Arial', handle.read())
                    with open(params_path, 'r', encoding='utf-8') as handle:
                        parameters = json.load(handle)
                    self.assertEqual(primary, parameters['input_file'])
                    self.assertEqual(secondary, parameters['secondary_input_file'])
                    self.assertEqual(
                        [path for path in (primary, secondary) if path],
                        result['state_updates']['last_input_files'],
                    )
                    audit_csvs = [
                        path for path in result['files']
                        if path.lower().endswith('.csv') and os.path.isfile(path)
                    ]
                    self.assertTrue(audit_csvs)

    def test_explicit_functional_plot_prompt_bypasses_auto_analysis(self):
        primary = str(BUNDLE / self.specs['multiomics_pathway_state_marker_matrix'][0])
        secondary = str(BUNDLE / self.specs['multiomics_pathway_state_marker_matrix'][1])
        prompt = f'''先理解任务并检查两个输入表，然后必须调用内置 generate_visualization_plot：
- plot_type: multiomics_pathway_state_marker_matrix
- file_path: {primary}
- secondary_file: {secondary}
- title: G2D NODE BH
- export_formats: [png, pdf, svg]
- dpi: 300
'''
        plan = self.window._build_ai_auto_analysis_plan(prompt)
        self.assertEqual(
            ['understand_user_request', 'generate_visualization_plot'],
            [step['tool'] for step in plan['steps']],
        )
        args = plan['steps'][1]['args']
        self.assertEqual('multiomics_pathway_state_marker_matrix', args['plot_type'])
        self.assertEqual(primary, args['file_path'])
        self.assertEqual(secondary, args['secondary_file'])
        self.assertEqual(['png', 'pdf', 'svg'], args['export_formats'])
        self.assertEqual(300, args['dpi'])

        wrong_model_plan = {
            'summary': 'generic fallback',
            'steps': [{'tool': 'auto_analyze_dataset', 'args': {'file_path': 'ATTACHED_FILE'}}],
        }
        normalized = self.window._normalize_ai_agent_plan_for_request(wrong_model_plan, prompt)
        self.assertEqual(
            ['understand_user_request', 'generate_visualization_plot'],
            [step['tool'] for step in normalized['steps']],
        )

    def test_multiple_functional_plot_blocks_keep_independent_inputs(self):
        male = str(BUNDLE / self.specs['protein_acetylation_logfc_scatter_male'][0])
        female = str(BUNDLE / self.specs['protein_acetylation_logfc_scatter_female'][0])
        prompt = f'''依次执行三个内置 generate_visualization_plot 步骤，每步 export_formats=[png,pdf,svg]、dpi=300：

1. plot_type: protein_acetylation_logfc_scatter_male
file_path: {male}

2. plot_type: protein_acetylation_logfc_scatter_female
file_path: {female}

3. plot_type: protein_acetylation_logfc_scatter_sex_panels
file_path: {male}
secondary_file: {female}
'''
        plan = self.window._build_ai_auto_analysis_plan(prompt)
        plot_steps = [step for step in plan['steps'] if step['tool'] == 'generate_visualization_plot']
        self.assertEqual(3, len(plot_steps))
        self.assertEqual(
            [
                'protein_acetylation_logfc_scatter_male',
                'protein_acetylation_logfc_scatter_female',
                'protein_acetylation_logfc_scatter_sex_panels',
            ],
            [step['args']['plot_type'] for step in plot_steps],
        )
        self.assertEqual(female, plot_steps[2]['args']['secondary_file'])
        self.assertTrue(all(step['args']['dpi'] == 300 for step in plot_steps))
        self.assertTrue(
            all(step['args']['export_formats'] == ['png', 'pdf', 'svg'] for step in plot_steps)
        )

    def test_all_packaged_page_prompts_route_only_to_functional_plot_steps(self):
        prompt_files = sorted(BUNDLE.rglob('G2D_AGENT_PROMPT.txt'))
        self.assertEqual(9, len(prompt_files))
        observed = []
        for prompt_file in prompt_files:
            with self.subTest(prompt_file=str(prompt_file)):
                prompt = prompt_file.read_text(encoding='utf-8-sig')
                plan = self.window._build_ai_auto_analysis_plan(prompt)
                tools = [step['tool'] for step in plan['steps']]
                self.assertEqual('understand_user_request', tools[0])
                self.assertNotIn('auto_analyze_dataset', tools)
                plot_steps = [
                    step for step in plan['steps']
                    if step['tool'] == 'generate_visualization_plot'
                ]
                self.assertTrue(plot_steps)
                self.assertTrue(all(step['args']['dpi'] == 300 for step in plot_steps))
                self.assertTrue(
                    all(
                        step['args']['export_formats'] == ['png', 'pdf', 'svg']
                        for step in plot_steps
                    )
                )
                observed.extend(step['args']['plot_type'] for step in plot_steps)
        self.assertEqual(set(self.specs), set(observed))
        self.assertEqual(len(self.specs), len(observed))

    def test_page_prompt_plan_executes_without_entering_auto_analysis(self):
        primary = str(BUNDLE / self.specs['multiomics_pathway_state_marker_matrix'][0])
        secondary = str(BUNDLE / self.specs['multiomics_pathway_state_marker_matrix'][1])
        prompt = f'''检查两个输入表后必须调用内置 generate_visualization_plot：
- plot_type: multiomics_pathway_state_marker_matrix
- file_path: {primary}
- secondary_file: {secondary}
- title: G2D NODE BH
- export_formats: [png]
- dpi: 90
'''
        plan = self.window._build_ai_auto_analysis_plan(prompt)
        with tempfile.TemporaryDirectory(prefix='g2d_page_prompt_e2e_') as output_root:
            self.window.ai_agent_runtime_output_root = output_root
            self.window.ai_agent_runtime_input_files = [primary, secondary]
            self.window.ai_agent_runtime_params = {}
            self.window.ai_agent_runtime_guidance = []
            self.window.ai_agent_preflight_understanding = {}
            summary = self.window._execute_ai_agent_plan(
                plan,
                lambda _message, _percent=None: None,
                lambda: None,
            )
            self.assertEqual('completed', summary['status'], summary['completion'])
            executed_tools = [item['tool'] for item in summary['results']]
            self.assertEqual(
                ['understand_user_request', 'generate_visualization_plot'],
                executed_tools,
            )
            images = [
                path for path in summary['output_files']
                if path.lower().endswith('.png')
            ]
            self.assertEqual(1, len(images))
            self.assertEqual(
                'multiomics_pathway_state_marker_matrix.png',
                os.path.basename(images[0]),
            )

    def test_all_packaged_page_prompts_execute_to_all_three_formats(self):
        prompt_files = sorted(BUNDLE.rglob('G2D_AGENT_PROMPT.txt'))
        self.assertEqual(9, len(prompt_files))
        executed_plot_types = []
        for prompt_file in prompt_files:
            with self.subTest(prompt_file=str(prompt_file)):
                prompt = prompt_file.read_text(encoding='utf-8-sig')
                plan = self.window._build_ai_auto_analysis_plan(prompt)
                plot_steps = [
                    step for step in plan['steps']
                    if step['tool'] == 'generate_visualization_plot'
                ]
                expected_count = len(plot_steps)
                input_files = []
                for step in plot_steps:
                    executed_plot_types.append(step['args']['plot_type'])
                    for key in ('file_path', 'secondary_file'):
                        value = step['args'].get(key)
                        if value and value not in input_files:
                            input_files.append(value)

                with tempfile.TemporaryDirectory(prefix='g2d_full_prompt_e2e_') as output_root:
                    self.window.ai_agent_runtime_output_root = output_root
                    self.window.ai_agent_runtime_input_files = input_files
                    self.window.ai_agent_runtime_params = {}
                    self.window.ai_agent_runtime_guidance = []
                    self.window.ai_agent_preflight_understanding = {}
                    summary = self.window._execute_ai_agent_plan(
                        plan,
                        lambda _message, _percent=None: None,
                        lambda: None,
                    )

                    self.assertEqual('completed', summary['status'], summary['completion'])
                    for extension in ('png', 'pdf', 'svg'):
                        figures = [
                            path for path in summary['output_files']
                            if path.casefold().endswith(f'.{extension}')
                            and os.path.basename(path) != 'ai_manual_reproduction_guide.pdf'
                        ]
                        self.assertEqual(expected_count, len(figures), figures)
                    svg_files = [
                        path for path in summary['output_files']
                        if path.casefold().endswith('.svg')
                    ]
                    for svg_file in svg_files:
                        with open(svg_file, 'r', encoding='utf-8') as handle:
                            self.assertIn('Arial', handle.read())

        self.assertEqual(set(self.specs), set(executed_plot_types))
        self.assertEqual(len(self.specs), len(executed_plot_types))


if __name__ == '__main__':
    unittest.main()
