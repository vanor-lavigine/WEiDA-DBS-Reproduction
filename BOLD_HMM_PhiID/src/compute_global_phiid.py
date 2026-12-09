from compute import IDX,log,process

def run(model):
    for row in IDX.itertuples():process(row,model,"global")
    log(5 if model=="singleframe" else 7,dict(model=model,scans=len(IDX)))
