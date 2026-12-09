from compute import IDX,STATES,log,process

def run(model):
    for row in IDX.itertuples():
        for scope in STATES:process(row,model,scope)
    log(6 if model=="singleframe" else 8,dict(model=model,scans=len(IDX)))
