"""Isolated precision-test numerics for the existing PyDESeq2 model.

The statistical model, data-derived prior, Wald test and BH/filtering rules are
preserved. Failed or insufficiently stationary dispersion optimizations are
re-evaluated using the SAME Cox-Reid/prior objective at 60 decimal digits.
"""
from __future__ import annotations

import io
import json
import os
from pathlib import Path
import platform
import sys
import tempfile
import time
import uuid

import mpmath
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize
from pydeseq2.default_inference import DefaultInference
from pydeseq2.dds import DeseqDataSet as NativeDeseqDataSet
from pydeseq2.ds import DeseqStats as NativeDeseqStats
from pydeseq2 import utils

POLICY_VERSION='g2d-precision-fast-20261015-r1'
DECIMAL_DIGITS=60
NATIVE_GRADIENT_LIMIT=1e-5
REFINED_GRADIENT_LIMIT=1e-6


def _projected_gradient(x,gradient,lower,upper):
    if x <= lower+1e-9 and gradient >= 0:
        return 0.0
    if x >= upper-1e-9 and gradient <= 0:
        return 0.0
    return abs(float(gradient))


def _native_objective(counts,X,mu,trend,prior,cr_reg,prior_reg):
    log_trend=np.log(trend)
    last_x=None
    last_result=None
    def evaluate(x):
        nonlocal last_x,last_result
        if last_x==x:
            return last_result
        alpha=np.exp(x)
        value=float(utils.nb_nll(counts,mu,alpha))
        gradient=float(alpha*utils.dnb_nll(counts,mu,alpha))
        if cr_reg:
            W=mu/(1+mu*alpha)
            M=(X.T*W)@X
            sign,logdet=np.linalg.slogdet(M)
            if sign <= 0:
                raise ValueError('Dispersion design information is not positive definite.')
            value += .5*logdet
            B=(X.T*(-alpha*W**2))@X
            gradient += .5*np.trace(np.linalg.solve(M,B))
        if prior_reg:
            value += (x-log_trend)**2/(2*prior)
            gradient += (x-log_trend)/prior
        last_x=x
        last_result=(float(value),float(gradient))
        return last_result
    return evaluate


class _PreciseObjective:
    def __init__(self,counts,X,mu,trend,prior,cr_reg,prior_reg):
        self.mp=mpmath.mp.clone()
        self.mp.dps=DECIMAL_DIGITS
        mp=self.mp
        self.y=[mp.mpf(int(v)) for v in counts]
        self.mu=[mp.mpf(float(v)) for v in mu]
        self.X=mp.matrix([[mp.mpf(float(v)) for v in row] for row in X])
        # X.T diag(w) X has only p*p entries. Precompute its nonzero
        # coefficients and evaluate weighted sums without an n*n matrix.
        self._gram_terms=[]
        if cr_reg:
            shared_terms={}
            for j in range(self.X.cols):
                for k in range(j,self.X.cols):
                    terms=tuple((i,self.X[i,j]*self.X[i,k]) for i in range(self.X.rows)
                                if self.X[i,j] and self.X[i,k])
                    shared_terms.setdefault(terms,[]).append((j,k))
            self._gram_terms=list(shared_terms.items())
        self.log_factorial=[mp.loggamma(v+1) for v in self.y]
        self.log_trend=mp.log(mp.mpf(float(trend)))
        self.prior=mp.mpf(float(prior)) if prior_reg else None
        self.cr_reg=cr_reg
        self.prior_reg=prior_reg
        self._last=None
        self._result=None
    def _weighted_information(self,weights,derivatives):
        """Same Cox-Reid information and derivative, in O(n*p*p) work."""
        mp=self.mp
        matrix=mp.matrix(self.X.cols)
        derivative=mp.matrix(self.X.cols)
        for terms,entries in self._gram_terms:
            total=mp.fsum(coefficient*weights[i] for i,coefficient in terms)
            delta=mp.fsum(coefficient*derivatives[i] for i,coefficient in terms)
            for j,k in entries:
                matrix[j,k]=matrix[k,j]=total
                derivative[j,k]=derivative[k,j]=delta
        return matrix,derivative
    def evaluate(self,x):
        key=float(x)
        if self._last==key:
            return self._result
        mp=self.mp
        z=mp.mpf(key)
        alpha=mp.exp(z)
        r=1/alpha
        loggamma_r=mp.loggamma(r)
        digamma_r=mp.digamma(r)
        value=mp.fsum([-mp.loggamma(y+r)+f+loggamma_r+r*mp.log1p(alpha*m)+y*mp.log1p(r/m)
                      for y,m,f in zip(self.y,self.mu,self.log_factorial)])
        gradient=-r*mp.fsum([digamma_r-mp.digamma(y+r)+mp.log1p(alpha*m)+(y-m)/(r+m)
                             for y,m in zip(self.y,self.mu)])
        if self.cr_reg:
            weights=[m/(1+m*alpha) for m in self.mu]
            M,B=self._weighted_information(weights,[-alpha*w*w for w in weights])
            determinant=mp.det(M)
            if determinant <= 0:
                raise ValueError('High-precision dispersion design information is singular.')
            value += mp.log(determinant)/2
            product=mp.inverse(M)*B
            gradient += mp.fsum(product[i,i] for i in range(product.rows))/2
        if self.prior_reg:
            value += (z-self.log_trend)**2/(2*self.prior)
            gradient += (z-self.log_trend)/self.prior
        self._last=key
        self._result=(value,gradient)
        return self._result


def fit_dispersion(counts,design_matrix,mu,alpha_hat,min_disp,max_disp,
                   prior_disp_var=None,cr_reg=True,prior_reg=False,optimizer='L-BFGS-B',
                   native_optimizer=None):
    start=time.perf_counter()
    y=np.asarray(counts)
    X=np.asarray(design_matrix,dtype=float)
    means=np.asarray(mu,dtype=float)
    if y.ndim!=1 or X.ndim!=2 or len(y)!=len(means) or len(y)!=len(X):
        raise ValueError('Invalid dimensions for dispersion estimation.')
    if (not np.isfinite(y).all() or np.any(y<0) or np.any(y!=np.round(y))
            or not np.isfinite(X).all() or not np.isfinite(means).all() or np.any(means<=0)):
        raise ValueError('Counts must be finite non-negative integers, design finite, and fitted means positive.')
    if not (np.isfinite(min_disp) and np.isfinite(max_disp) and 0<min_disp<max_disp):
        raise ValueError('Dispersion bounds must be finite, positive and increasing.')
    if prior_reg and (prior_disp_var is None or not np.isfinite(prior_disp_var) or prior_disp_var<=0):
        raise ValueError('MAP dispersion estimation requires a positive prior variance.')
    if not np.isfinite(alpha_hat) or alpha_hat<=0:
        raise ValueError('Initial dispersion must be positive and finite.')
    lower,upper=float(np.log(min_disp)),float(np.log(max_disp))
    initial=float(np.clip(np.log(alpha_hat),lower,upper))
    evaluate=_native_objective(y,X,means,float(alpha_hat),prior_disp_var,cr_reg,prior_reg)
    optimize=native_optimizer or minimize
    native=optimize(lambda q:evaluate(float(q[0]))[0],np.array([initial]),
        jac=lambda q:np.array([evaluate(float(q[0]))[1]]),method='L-BFGS-B',bounds=[(lower,upper)])
    native_x=float(np.clip(native.x[0],lower,upper))
    native_gradient=float(evaluate(native_x)[1])
    projected=_projected_gradient(native_x,native_gradient,lower,upper)
    row={'prior_reg':bool(prior_reg),'cr_reg':bool(cr_reg),
         'prior_disp_var':float(prior_disp_var) if prior_reg else None,
         'initial_dispersion':float(alpha_hat),'native_success':bool(native.success),
         'native_message':str(native.message),'native_status':int(native.status),
         'native_iterations':int(native.nit),'native_dispersion':float(np.exp(native_x)),
         'native_projected_gradient':projected,'precision_policy':POLICY_VERSION,
         'refined':False,'decimal_digits':None}
    if native.success and np.isfinite(native.fun) and projected<=NATIVE_GRADIENT_LIMIT:
        value=float(np.exp(native_x))
        row.update(method='native_verified',final_dispersion=value,
                   final_projected_gradient=projected,accepted=True)
    else:
        precise=_PreciseObjective(y,X,means,float(alpha_hat),prior_disp_var,cr_reg,prior_reg)
        refined=minimize(lambda q:float(precise.evaluate(float(q[0]))[0]),np.array([native_x]),
            jac=lambda q:np.array([float(precise.evaluate(float(q[0]))[1])]),
            method='L-BFGS-B',bounds=[(lower,upper)],
            options={'gtol':1e-8,'ftol':1e-15,'maxiter':300,'maxls':60})
        chosen=float(np.clip(refined.x[0],lower,upper))
        gradient=float(precise.evaluate(chosen)[1])
        residual=_projected_gradient(chosen,gradient,lower,upper)
        method='high_precision_verified'
        if not np.isfinite(residual) or residual>REFINED_GRADIENT_LIMIT:
            # A deterministic bounded search uses the SAME objective and prior.
            # Refine every stationary point bracket, then compare precise values.
            grid=np.unique(np.r_[np.linspace(lower,upper,41),initial,native_x,chosen])
            gradients=[float(precise.evaluate(float(point))[1]) for point in grid]
            candidates=[lower,upper]
            for left,right,gl,gr in zip(grid[:-1],grid[1:],gradients[:-1],gradients[1:]):
                if gl==0:
                    candidates.append(float(left))
                if gl*gr<0:
                    candidates.append(float(brentq(lambda q:float(precise.evaluate(q)[1]),
                        float(left),float(right),xtol=1e-12,rtol=1e-14,maxiter=150)))
            chosen=min(candidates,key=lambda q:precise.evaluate(q)[0])
            residual=_projected_gradient(chosen,float(precise.evaluate(chosen)[1]),lower,upper)
            method='high_precision_bounded_search'
        if not np.isfinite(residual) or residual>REFINED_GRADIENT_LIMIT:
            raise RuntimeError('High-precision dispersion estimate failed stationarity verification; '+
                f'native={native.message}; residual={residual:g}')
        value=float(np.clip(np.exp(chosen),min_disp,max_disp))
        row.update(method=method,refined=True,decimal_digits=DECIMAL_DIGITS,
                   refined_success=bool(refined.success),refined_message=str(refined.message),
                   final_dispersion=value,final_projected_gradient=residual,accepted=True)
    row['seconds']=round(time.perf_counter()-start,6)
    return value,True,row


class PrecisionInference(DefaultInference):
    def __init__(self,*args,**kwargs):
        kwargs['n_cpus']=1
        super().__init__(*args,**kwargs)
        self.precision_batches=[]
    def alpha_mle(self,counts,design_matrix,mu,alpha_hat,min_disp,max_disp,
                  prior_disp_var=None,cr_reg=True,prior_reg=False,optimizer='L-BFGS-B'):
        rows=[]
        values=[]
        for i in range(counts.shape[1]):
            value,accepted,row=fit_dispersion(counts[:,i],design_matrix,mu[:,i],alpha_hat[i],
                min_disp,max_disp,prior_disp_var,cr_reg,prior_reg,optimizer)
            row['gene_position']=i
            rows.append(row)
            values.append(value)
        self.precision_batches.append({'stage':'MAP' if prior_reg else 'genewise',
                                      'rows':rows,'gene_count':len(values)})
        return np.asarray(values),np.ones(len(values),dtype=bool)


def _log_root():
    base=Path(os.environ.get('LOCALAPPDATA') or tempfile.gettempdir())
    return base/'Gene2DiseaseTools_PrecisionFast'/'precision_logs'


def export_model_diagnostics(dds):
    folder=_log_root()/(time.strftime('%Y%m%d_%H%M%S')+'_'+uuid.uuid4().hex[:10])
    folder.mkdir(parents=True,exist_ok=False)
    main_genes=list(map(str,dds.non_zero_genes))
    refit_genes=list(map(str,dds.counts_to_refit.var_names)) if hasattr(dds,'counts_to_refit') else []
    rows=[]
    for batch_index,batch in enumerate(dds.inference.precision_batches):
        labels=main_genes if batch_index<2 else refit_genes
        matched=len(labels)==batch['gene_count']
        for record in batch['rows']:
            i=record['gene_position']
            rows.append({**record,'batch':batch_index,'stage':batch['stage'],
                         'scope':'original' if batch_index<2 else 'Cook_refit',
                         'gene':labels[i] if matched else f'unresolved_position_{i}',
                         'gene_label_resolved':matched})
    diagnostics=pd.DataFrame(rows)
    diagnostics.to_csv(folder/'dispersion_solver_diagnostics.csv.gz',index=False,compression='gzip',encoding='utf-8-sig')
    dds.var.to_csv(folder/'gene_model_parameters.csv.gz',compression='gzip',encoding='utf-8-sig')
    dds.obsm['design_matrix'].to_csv(folder/'design_matrix.csv',encoding='utf-8-sig')
    dds.obs[['size_factors']].to_csv(folder/'size_factors.csv',encoding='utf-8-sig')
    config=io.StringIO()
    try:
        from contextlib import redirect_stdout
        with redirect_stdout(config):
            np.show_config()
    except Exception as exc:
        config.write(str(exc))
    summary={'precision_policy':POLICY_VERSION,'decimal_digits_for_refinement':DECIMAL_DIGITS,
      'prior_fixed':False,'prior_disp_var':float(dds.uns['prior_disp_var']),
      'squared_logres':float(dds.uns['_squared_logres']),
      'sample_count':dds.n_obs,'gene_count':dds.n_vars,
      'design':str(dds.design),'solver_calls':len(rows),
      'high_precision_refinements':int(diagnostics.refined.sum()) if len(rows) else 0,
      'native_failures':int((~diagnostics.native_success).sum()) if len(rows) else 0,
      'audit_directory':str(folder),'python':sys.version,'platform':platform.platform(),
      'processor':platform.processor(),'numpy_config':config.getvalue(),
      'numeric_threads':{k:os.environ.get(k) for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']}}
    (folder/'precision_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    dds.precision_summary=summary
    dds.precision_diagnostics=diagnostics
    return summary


class PrecisionDeseqDataSet(NativeDeseqDataSet):
    def __init__(self,*args,**kwargs):
        if kwargs.get('inference') is None:
            kwargs['inference']=PrecisionInference(n_cpus=1)
        super().__init__(*args,**kwargs)
    def deseq2(self,*args,**kwargs):
        super().deseq2(*args,**kwargs)
        if isinstance(self.inference,PrecisionInference):
            export_model_diagnostics(self)


class PrecisionDeseqStats(NativeDeseqStats):
    def summary(self,*args,**kwargs):
        super().summary(*args,**kwargs)
        info=getattr(self.dds,'precision_summary',None)
        if not info:
            return
        folder=Path(info['audit_directory'])/('contrast_'+uuid.uuid4().hex[:10])
        folder.mkdir(parents=True)
        self.results_df.to_csv(folder/'unshrunk_wald_results.csv.gz',compression='gzip',encoding='utf-8-sig')
        if self.independent_filter:
            from scipy.stats import false_discovery_control
            lower=float(np.mean(self.base_mean==0))
            theta=np.linspace(lower,.95 if lower<.95 else 1,50)
            cutoffs=np.quantile(self.base_mean,theta)
            sizes,counts=[],[]
            for cutoff in cutoffs:
                use=self.base_mean.ge(cutoff)&self.p_values.notna()
                p=self.p_values.loc[use]
                adjusted=false_discovery_control(p,method='bh') if len(p) else np.array([])
                sizes.append(int(use.sum()))
                counts.append(int((adjusted<self.alpha).sum()))
            counts=np.asarray(counts)
            smoothed=utils.lowess(theta,counts,frac=1/5)
            positive=counts>0
            threshold=float(smoothed.max()-np.sqrt(np.mean((counts[positive]-smoothed[positive])**2))) if positive.any() else None
            j=0
            if counts.max()>10 and threshold is not None and (counts>threshold).any():
                j=int(np.flatnonzero(counts>threshold)[0])
            curve=pd.DataFrame({'candidate_index':range(50),'quantile':theta,'baseMean_cutoff':cutoffs,
                'bh_test_count':sizes,'rejections_at_alpha':counts,'lowess':smoothed,
                'selection_threshold':threshold,'chosen':np.arange(50)==j})
            curve.to_csv(folder/'independent_filter_candidates.csv',index=False,encoding='utf-8-sig')
            expected=self.base_mean.ge(cutoffs[j])&self.p_values.notna()
            summary={'precision_policy':POLICY_VERSION,'statistical_rules_modified':False,
                'contrast':str(self.contrast),'alpha':self.alpha,'chosen_candidate':j,
                'chosen_baseMean_cutoff':float(cutoffs[j]),'bh_test_count':sizes[j],
                'padj_mask_verified':bool(expected.equals(self.padj.notna())),
                'independent_filter':True,'directory':str(folder)}
        else:
            summary={'precision_policy':POLICY_VERSION,'statistical_rules_modified':False,
                     'contrast':str(self.contrast),'alpha':self.alpha,'independent_filter':False,
                     'directory':str(folder)}
        (folder/'filter_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
        self.precision_filter_summary=summary


def record_precision_stage(context,dds):
    if context is None or not hasattr(dds,'precision_summary'):
        return
    from .task_artifacts import record_stage
    record_stage(context,'precision_model_diagnostics',
        precision_summary=dds.precision_summary,dispersion_solver_diagnostics=dds.precision_diagnostics,
        gene_model_parameters=dds.var,design_matrix=dds.obsm['design_matrix'],
        size_factors=dds.obs[['size_factors']])


def smoke_reference():
    # A synthetic full-rank design tests a forced native failure with a prior.
    from types import SimpleNamespace
    X=np.c_[np.ones(8),[0]*4+[1]*4]
    y=np.array([80,110,92,100,150,180,170,160])
    mu=np.array([95.]*4+[165.]*4)
    forced=lambda *a,**k:SimpleNamespace(success=False,message='forced diagnostic failure',
        status=2,nit=0,fun=np.nan,x=np.array([np.log(.2)]))
    value,accepted,row=fit_dispersion(y,X,mu,.2,1e-8,8,prior_disp_var=.5,
                                     prior_reg=True,native_optimizer=forced)
    assert accepted and row['refined'] and row['prior_reg']
    assert row['final_projected_gradient']<=REFINED_GRADIENT_LIMIT
    return {'policy':POLICY_VERSION,'forced_failure_kept_prior':True,
            'dispersion':value,'projected_gradient':row['final_projected_gradient'],
            'mpmath_version':mpmath.__version__}


def smoke_real_reference():
    root=Path(sys._MEIPASS) if getattr(sys,'frozen',False) else Path(__file__).resolve().parents[1]
    reference=json.loads((root/'resources/precision_test/reference_cases.json').read_text(encoding='utf-8'))
    rows=[]
    for case in reference['cases']:
        value,accepted,row=fit_dispersion(np.asarray(case['counts']),np.asarray(case['design']),
            np.asarray(case['mu']),case['trend'],1e-8,19,prior_disp_var=case['prior_variance'],prior_reg=True)
        error=abs(value-case['expected_MAP_dispersion'])
        assert accepted and error < 1e-8,(case['gene'],value,case['expected_MAP_dispersion'],error)
        rows.append({'gene':case['gene'],'dispersion':value,'reference_error':error,
                     'refined':row['refined']})
    return {'independent_reference_digits':70,'cases':rows,'prior_fixed':False}
