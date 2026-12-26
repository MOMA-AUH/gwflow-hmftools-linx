import unittest

from gwflow_hmftools_linx import LinxReference, linx

FILES = ("purity", "purple_qc", "somatic_copy_numbers", "gene_copy_numbers",
         "somatic_drivers", "somatic_sv_vcf", "somatic_sv_tbi")


def build(**changes):
    args = dict(tumor="T", purple={k: k + ".file" for k in FILES},
                reference=LinxReference("genes", "transcripts", "proteins", "splice", "panel", "fusions"),
                resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/linx.sif")
    return linx(**(args | changes))


class LinxTests(unittest.TestCase):
    def test_purple_dependencies_and_reports(self):
        task = build()
        target = task.targets["process"]
        self.assertEqual(len(task.inputs), 13)
        self.assertEqual(target.stage_as["purple/T.purple.sv.vcf.gz.tbi"], "somatic_sv_tbi.file")
        self.assertEqual(target.stage_as["purple/T.purple.qc"], "purple_qc.file")
        self.assertEqual(set(task.retained), {"svs", "clusters", "links", "breakends", "fusions",
                                              "drivers", "driver_catalog", "vis_sv_data",
                                              "vis_segments", "vis_copy_number", "vis_fusion",
                                              "vis_gene_exon", "vis_protein_domain"})

    def test_missing_input(self):
        for name in FILES:
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, name):
                build(purple={k: k for k in FILES if k != name})
        for args in (dict(tumor="invalid/"), dict(reference=None), dict(resources={}), dict(image="relative")):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)

    def test_germline_uses_only_germline_calls_and_annotation_inputs(self):
        from gwflow_hmftools_linx import linx_germline
        args = dict(tumor="T", reference=LinxReference("genes", "transcripts", "proteins", "splice", "panel", "fusions"),
                    resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/linx.sif")
        calls = {"germline_sv_vcf": "calls.gz", "germline_sv_tbi": "calls.idx", "somatic_sv_vcf": "other.gz"}
        analysis = linx_germline(purple=calls, **args)
        self.assertCountEqual(analysis.inputs, ["calls.gz", "calls.idx", "genes", "transcripts",
                                                "proteins", "splice", "panel"])
        self.assertEqual(set(analysis.retained), {"svs", "clusters", "links", "breakends",
                                                  "disruptions", "driver_catalog"})
        self.assertEqual(analysis.retained["disruptions"][1], "T.linx.germline.disruption.tsv")
        for missing in ("germline_sv_vcf", "germline_sv_tbi"):
            with self.subTest(missing=missing), self.assertRaisesRegex(ValueError, missing):
                linx_germline(purple={k: v for k, v in calls.items() if k != missing}, **args)

    def test_plot_inputs_and_archive(self):
        from gwflow_hmftools_linx import linx_visualize
        reports = {key: key + ".tsv" for key in build().retained}
        args = dict(tumor="T", annotations=reports,
                    reference=LinxReference("genes", "transcripts", "proteins", "splice", "panel", "fusions"),
                    amber={"b_allele_frequencies": "baf.gz"}, cobalt={"read_depth_ratios": "ratio.gz"},
                    purple={"purple_segments": "segments.tsv", "somatic_drivers": "drivers.tsv"},
                    resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/linx.sif")
        plots = linx_visualize(**args)
        self.assertEqual(plots.retained["reportable_plots"][1], "T.linx.reportable.zip")
        self.assertTrue({"ratio.gz", "baf.gz", "segments.tsv", "drivers.tsv",
                         "vis_fusion.tsv", "vis_sv_data.tsv", "breakends.tsv"} <= set(plots.inputs))
        for key in ("purple", "annotations", "amber", "cobalt"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                linx_visualize(**(args | {key: {}}))
