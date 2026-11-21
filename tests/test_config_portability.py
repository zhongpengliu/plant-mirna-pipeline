import ast,csv,unittest
from pathlib import Path
R=Path(__file__).resolve().parents[1]
class ConfigurationPortability(unittest.TestCase):
 def test_site_absolute_roots_not_in_active_08_11_programs(self):
  paths=[R/'modules'/n/'run.slurm' for n in ['08_differential_expression','09_target_prediction','10_degradome','11_enrichment_validation']]
  paths += [R/'modules'/n/'lib/current_inputs.py' for n in ['09_target_prediction','11_enrichment_validation']]
  for p in paths:self.assertNotIn('/public/home/',p.read_text(),str(p))
 def test_08_write_destination_is_in_current_project(self):
  with (R/'modules/08_differential_expression/config/set_manifest.tsv').open() as f:
   for row in csv.DictReader(f,delimiter='\t'):
    try:Path(row['results_dir']).resolve().relative_to(R.resolve())
    except ValueError:self.fail('08 write destination outside current tree')
 def test_exploratory_helpers_not_standard_entry_dependencies(self):
  s=(R/'modules/08_differential_expression/run.slurm').read_text();self.assertNotIn('python3 "$MODULE_DIR/lib/build_08_sets.py"',s)
