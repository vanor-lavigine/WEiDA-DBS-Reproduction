from compute import IDX,TRANS,MODELS,log,process

def run():
    for model in MODELS:
        for row in IDX.itertuples():
            for scope in TRANS:process(row,model,scope)
    log(9,dict(scopes=len(IDX)*len(TRANS)*len(MODELS)))
