"""Unit tests for fixed-universe PC sweep scoring (no PLINK2 required)."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import sys

import pandas as pd
import numpy as np
from pc_sweep import summarize, main


class SweepTests(unittest.TestCase):
    def setUp(self):
        self.truth = pd.DataFrame({'ID': ['a','b','c','d'], 'causal': [0,0,1,0],
                                   'fst': [.1,.2,.3,.4], 'null': [1,1,0,0]})
        self.good = pd.DataFrame({'ID':['a','b','c','d'], 'CHISQ':[1.,2.,30.,100.],
                                  'P':[.2,.1,.001,1e-9]})

    def test_common_valid_variants_and_ld_mask(self):
        second = self.good.copy()
        second.loc[3,'P'] = np.nan
        table = summarize({2:second,0:self.good}, self.truth)
        self.assertEqual(table.k.tolist(), [0,2])
        self.assertEqual(table.variants_scored.tolist(), [3,3])
        self.assertEqual(table.false_pos_bonferroni.tolist(), [0,0])
        self.assertEqual(table.causal_found_bonferroni.tolist(), [1,1])

    def test_excludes_ld_proxies_from_null(self):
        table = summarize({0:self.good}, self.truth)
        self.assertEqual(table.false_pos_bonferroni.tolist(), [0])

    def test_duplicate_ids_rejected(self):
        with self.assertRaisesRegex(ValueError,'Duplicate'):
            summarize({0:pd.concat([self.good,self.good])},self.truth)

    def test_no_common_null_rejected(self):
        with self.assertRaisesRegex(ValueError,'null'):
            summarize({0:self.good.iloc[2:]},self.truth)

    def test_cli_mocked_plink(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); sim=root/'sim'; pcs=root/'pcs'; out=root/'out'
            sim.mkdir(); pcs.mkdir()
            for f in ['cohort.bed','cohort.bim','cohort.fam','pheno.txt']:
                (sim/f).touch()
            self.truth.to_csv(sim/'truth_snps.tsv',sep='\t',index=False)
            pd.DataFrame({'FID':['a'],'IID':['a'],'PC1':[1.],'PC2':[2.]}).to_csv(pcs/'pcs_covar.txt',sep=' ',index=False)
            def fake_glm(sim_dir, out_dir, covar, threads, log):
                log.append('mock plink2')
                if covar is not None:
                    self.assertEqual(pd.read_csv(covar,sep=' ').columns.tolist(), ['FID','IID','PC1','PC2'])
                return self.good.copy()
            argv=['pc_sweep.py','--sim',str(sim),'--pcs',str(pcs),'--out',str(out),'--ks','0','2']
            with patch.object(sys,'argv',argv), patch('pc_sweep.plink_glm', side_effect=fake_glm) as glm:
                main()
                self.assertEqual(glm.call_count,2)
                self.assertIsNone(glm.call_args_list[0].args[2])
            self.assertTrue((out/'pc_sweep.png').is_file())
            self.assertTrue((out/'commands.sh').is_file())
            self.assertEqual(pd.read_csv(out/'pc_sweep.tsv',sep='\t').k.tolist(),[0,2])
            with patch.object(sys,'argv',argv), self.assertRaises(SystemExit):
                main()


if __name__ == '__main__':
    unittest.main()
