import pyaging as pya, warnings, json, torch, sys
warnings.filterwarnings("ignore")
out={}
for name in ["hannum","weidner","bocklandt","vidalbralo","zhangen","zhangblup","zhangmortality","pedbe","lin","dnamtl","dunedinpace","grimage","grimage2"]:
    try:
        m = pya.pred.load_clock(name, verbose=False)
    except Exception as e:
        print(name,"ERR",e); continue
    d={"class":type(m).__name__,"meta":{k:(v if isinstance(v,(str,int,float,bool,type(None))) else str(v)) for k,v in m.metadata.items() if k not in ('citations',)},
       "features":list(m.features),
       "reference_values": None if m.reference_values is None else [float(x) if x==x else None for x in (m.reference_values.tolist() if hasattr(m.reference_values,'tolist') else m.reference_values)],
       "preprocess_name":m.preprocess_name if hasattr(m,'preprocess_name') else None,
       "postprocess_name":m.postprocess_name if hasattr(m,'postprocess_name') else None,
       "preprocess_dependencies":str(getattr(m,'preprocess_dependencies',None))[:200],
       "postprocess_dependencies":str(getattr(m,'postprocess_dependencies',None))[:200]}
    bm=m.base_model
    if hasattr(bm,'linear'):
        d["weights"]=bm.linear.weight.detach().double().flatten().tolist()
        d["bias"]=bm.linear.bias.detach().double().flatten().tolist()
    d["base_model"]=str(bm)[:300]
    out[name]=d
    print(name,d["class"],len(d["features"]),d.get("bias"),d["base_model"].replace("\n"," ")[:120], d["meta"].get("notes","")[:200] if d["meta"].get("notes") else "")
json.dump(out,open("pya_models.json","w"))
