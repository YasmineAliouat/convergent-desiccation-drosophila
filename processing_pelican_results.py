def bestGenes(file, treshold):
    with open(file) as f:
        occurences={}
        for i in range(0,treshold):
            line=f.readline()
            listLine=line.strip().split("\t")
            gene=listLine[0]
            if gene in occurences:
                occurences[gene]+=1
            else:
                occurences[gene]=1
    return occurences