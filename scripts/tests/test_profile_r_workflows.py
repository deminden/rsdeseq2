"""Exact comparison of fitted R workflow payloads."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
RSCRIPT = os.environ.get('RSDESEQ2_TEST_RSCRIPT') or shutil.which('Rscript')


@unittest.skipUnless(RSCRIPT, 'Rscript is needed for workflow payload comparison')
class WorkflowPayloadComparison(unittest.TestCase):
    def test_comparison_requires_exact_values_and_attributes(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source = r'''
directory <- commandArgs(TRUE)[[1L]]
fit <- structure(list(coefficients=matrix(c(1,0),nrow=1),
  standardErrors=c(.125,.25)),class="rsdeseq2RustFit")
payload <- list(fitted=fit,output=data.frame(pvalue=.5))
saveRDS(payload,file.path(directory,"baseline.rds"))
variants <- list(
  identical=function(x) x,
  ulp=function(x) {x$output$pvalue[1] <- .5 + .Machine$double.eps/2; x},
  sign=function(x) {x$fitted$coefficients[1,2] <- -0.0; x},
  class=function(x) {class(x$fitted) <- NULL; x})
for (name in names(variants)) {
  saveRDS(variants[[name]](payload),file.path(directory,paste0(name,".rds")))
}
'''
            subprocess.run([RSCRIPT, '--vanilla', '-e', source, str(directory)],
                           check=True, capture_output=True, text=True)
            for name in ('identical', 'ulp', 'sign', 'class'):
                with self.subTest(name=name):
                    result = subprocess.run(
                        [RSCRIPT, '--vanilla',
                         str(ROOT/'scripts/validation/compare_r_workflow_payloads.R'),
                         str(directory/'baseline.rds'), str(directory/f'{name}.rds')],
                        capture_output=True, text=True)
                    self.assertEqual(result.returncode == 0, name == 'identical', result.stderr)
