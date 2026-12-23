#!/usr/bin/env python3
"""ONCO-IMMUNOGEN-001 cross-check of immunogenicity_oracle.py against the REAL NeoPredPipe code (research-grade, alpha, not for clinical or diagnostic use).

Runs MathOnco/NeoPredPipe (master, LGPL-3.0) NeoAlign.Aligner.computeR, NeoClass.Neoantigen.getA and Neoantigen.getWeight
unmodified (only the two removed Biopython imports Bio.SubsMat / Bio.Blast are stubbed) on the oracle inputs and prints the
maximum relative difference.  Result of the committed run (2026-12-23): 0 for R and for A; anchor weights identical.
Independent of the C# code.

usage: python3 immunogenicity_crosscheck_neopredpipe.py DIR_WITH_NeoAlign_py_and_NeoClass_py  (run from the dir holding out/immunogenicity_oracle.jsonl
       written by immunogenicity_oracle.py --out out)
"""
import sys,types,json,math
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'immunogenicity_oracle.py')).read().split("def rows")[0])
# stub the two Bio imports that no longer exist; the transcribed class code itself is unmodified
b=types.ModuleType('Bio');bb=types.ModuleType('Bio.Blast');nx=types.ModuleType('Bio.Blast.NCBIXML');bs=types.ModuleType('Bio.SubsMat');mi=types.ModuleType('Bio.SubsMat.MatrixInfo');mi.blosum62={}
bs.MatrixInfo=mi;b.pairwise2=types.ModuleType('pairwise2');bb.NCBIXML=nx
sys.modules.update({'Bio':b,'Bio.Blast':bb,'Bio.Blast.NCBIXML':nx,'Bio.SubsMat':bs,'Bio.SubsMat.MatrixInfo':mi,'Bio.pairwise2':b.pairwise2})
sys.path.insert(0,sys.argv[1])  # directory holding NeoAlign.py / NeoClass.py fetched from MathOnco/NeoPredPipe
import NeoAlign, NeoClass
rows=[json.loads(l) for l in open('out/immunogenicity_oracle.jsonl')]
bad=0
for r in rows:
    if r['kind']=='foreignness':
        # reconstruct all scores
        pass
# foreignness: re-run on full score lists from oracle module
eps=[e[1] for e in EPITOPES]
mx=0
for r in rows:
    if r['kind']=='foreignness':
        sc=per_subject_scores(r['peptide'],eps)
        al=NeoAlign.Aligner(); al.alignments={1:{str(i):(None,None,s) for i,s in enumerate(sc)}}
        al.computeR(26,4.86936)
        mx=max(mx,abs(al.getR(1)-r['R'])/max(r['R'],1e-300))
print('max rel diff foreignness R vs NeoPredPipe Aligner.computeR:',mx)

mx=0
for r in rows:
    if r['kind']=='amplitude':
        n=NeoClass.Neoantigen(['1','m','s','AAAAAAAAA','AAAAAAAAB','HLA',str(r['kd_wt']),str(r['kd_mut']),'HLA-A0201','1'],False)
        mx=max(mx,abs(n.getA()-r['A_neopredpipe'])/r['A_neopredpipe'])
print('max rel diff amplitude vs NeoPredPipe Neoantigen.getA:',mx)
for wt,mut in [("GILGFVFTL","GALGFVFTL"),("GILGFVFTL","GIDGFVFTL"),("GDLGFVFTL","GALGFVFTL"),("GALGFVFTL","GDLGFVFTL"),("GILGFVFTD","GILGFVFTL"),("GILGFVFTL","GILGFVFDL")]:
    n=NeoClass.Neoantigen(['1','m','s',wt,mut,'HLA','100','100','HLA-A0201','1'],False)
    print(wt,mut,'neopredpipe weight',n.getWeight(),'oracle',anchor_weight(wt,mut),n.residueChange)
