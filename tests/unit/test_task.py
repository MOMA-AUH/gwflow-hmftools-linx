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
                                              "drivers", "driver_catalog"})

    def test_missing_input(self):
        for name in FILES:
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, name):
                build(purple={k: k for k in FILES if k != name})
        for args in (dict(tumor="invalid/"), dict(reference=None), dict(resources={}), dict(image="relative")):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)
