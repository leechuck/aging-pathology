"""Independent numerical and semantic checks of reanalysis outputs."""
from pathlib import Path
import json,unittest
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from scipy.optimize import linprog
P=Path(__file__).resolve().parents[2];O=P/'code/results/reanalysis'
def read(f):return pd.read_csv(O/f,sep='\t')
class ReanalysisTests(unittest.TestCase):
 def test_func_probabilities_and_direction(self):
  a=read('enrichment.tsv');rng=np.random.default_rng(32);q=a.iloc[rng.choice(len(a),200,replace=False)];over=hypergeom.sf(q.affected-1,q.N,q.K,q.n);under=hypergeom.cdf(q.affected,q.N,q.K,q.n)
  np.testing.assert_allclose(q.p,np.minimum(1,2*np.minimum(over,under)),rtol=1e-10,atol=1e-14)
  self.assertTrue(a.q.between(0,1).all());self.assertTrue((a.q+1e-14>=a.p).all())
 def test_cmh_undefined_tests_retained(self):
  a=read('cmh.tsv');self.assertTrue(np.isfinite(a.p).all());self.assertTrue(np.isfinite(a.q).all());self.assertTrue((a.loc[a.informative==0,'p']==1).all());self.assertTrue((a.q<.05).any())
 def test_anatomical_model_scope(self):
  a=read('age_models_anatomical.tsv');s=read('anatomical_scope.tsv');self.assertEqual(len(a[a.model=='plus_year']),len(s));self.assertFalse(((a.model=='sex_interaction')&(a.sex_scope!='both')).any())
  x=read('anatomy_sex_conflicts.tsv');self.assertEqual(x.mouse.nunique(),7);self.assertTrue((x.Sex!=x.sex_scope).all())
 def test_annotation_and_severity_integrity(self):
  d=read('diagnoses.tsv');inc=d[d.exclusion=='included'];self.assertFalse(inc.MPATH.isin(['MPATH_458','MPATH_483']).any());self.assertGreater(inc.score.isna().sum(),2000)
  p=read('presence_PAMT_direct.tsv').set_index('mouse');pairs=inc[['mouse','PAMT']].drop_duplicates();self.assertEqual(int(p.sum().sum()),len(pairs))
  for mouse,term in pairs.sample(100,random_state=7).itertuples(index=False,name=None):self.assertEqual(p.loc[mouse,term],1)
 def test_sharp_burden_bounds(self):
  m=read('mice.tsv');m=m[m.cohort.isin(['12M','20M'])];X=pd.get_dummies(m[['strain','sex','year']].astype(str),drop_first=True,dtype=float);X.insert(0,'age20',m.age20.to_numpy());X.insert(0,'intercept',1.);X=X.to_numpy();e=np.zeros(X.shape[1]);e[1]=1;w=np.linalg.lstsq(X.T,e,rcond=None)[0]
  lower=m.contrib_lower.to_numpy();upper=m.contrib_upper.to_numpy();lo=np.dot(w,np.where(w>=0,lower,upper));hi=np.dot(w,np.where(w>=0,upper,lower));b=read('burden_bounds.tsv');np.testing.assert_allclose(b.estimate,[lo,hi],atol=1e-10)
  optimum=linprog(w,bounds=list(zip(lower,upper)),method='highs');self.assertTrue(optimum.success);self.assertAlmostEqual(optimum.fun,lo,places=10)
 def test_survival_cohort_separation(self):
  p=read('lifespan_predictions.tsv');self.assertEqual(set(p.cohort),{'12M','20M'});g=p.groupby('cohort').n_pairs.mean();self.assertGreater(abs(g.iloc[1]-g.iloc[0]),1)
  raw=pd.read_csv(P/'code/data/sources/Yuan2.csv');km=read('lifespan_KM.tsv');self.assertEqual(km.n.sum(),len(raw));self.assertEqual(km.events.sum(),(raw.censor==0).sum())
 def test_kinship_is_positive_semidefinite(self):
  k=read('kinship_matrix.tsv').set_index('strain').to_numpy();np.testing.assert_allclose(k,k.T,atol=1e-10);self.assertGreater(np.linalg.eigvalsh(k).min(),-1e-9);self.assertAlmostEqual(np.diag(k).mean(),1)
 def test_historical_reasoner(self):
  a=json.loads((O/'owl_reasoner.json').read_text());self.assertTrue(a['consistent']);self.assertTrue(a['owl2dl']);self.assertEqual(a['unsatisfiable'],[]);e=read('owl_edge_entailment.tsv');self.assertGreater((e.status=='entailed').sum(),7000);self.assertFalse((e.status=='not_entailed').any())
 def test_ordinal_rows_and_diagnostics(self):
  a=read('ordinal_models.tsv');self.assertTrue(a.term.str.match('^(MPATH_|PAM_)').all());self.assertTrue(np.isfinite(a.q).all());d=read('ordinal_diagnostics.tsv');self.assertEqual(set(a.term),set(d.term));self.assertTrue(np.isfinite(d.p_nonparallel).any())
 def test_profile_analysis_completeness(self):
  a=read('profiles.tsv');self.assertEqual(len(a),36);self.assertEqual(set(a.representation),{'PAMT_direct','PAMT','MPATH'});self.assertTrue(np.isfinite(a.q).all());np.testing.assert_allclose(a.adjusted_R2,1-(1-a.R2)*(a.n-1)/(a.n-a.k),rtol=1e-12)
  b=read('profiles_adjusted.tsv');self.assertEqual(len(b),9);self.assertEqual(set(b.target),{'age20','sex','strain'});self.assertTrue(b.q.between(0,1).all())
 def test_cooccurrence_semantic_exclusions_and_stability(self):
  a=read('cooccurrence.tsv');self.assertEqual(len(a),180);self.assertTrue((a.converged==1).all());scope=read('anatomical_scope.tsv').set_index('term').sex_scope
  for r in a.itertuples():self.assertFalse({scope[r.a],scope[r.b]}=={'F','M'})
  st=read('cooccurrence_stability.tsv');self.assertTrue((st.converged==1).all());hits=a[a.q<.05];self.assertEqual(set(zip(hits.a,hits.b)),set(zip(st.a,st.b)))
 def test_paper_figures_exist(self):
  for f in ['design','age','profiles','lifespan']:self.assertGreater((P/'paper/figures/reanalysis'/f'{f}.pdf').stat().st_size,1000)
if __name__=='__main__':unittest.main(verbosity=2)
