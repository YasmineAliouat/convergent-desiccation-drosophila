def len_alignment(file_path: str):
    n_species = 0
    naa = 0
    with open(file_path, "r") as f:
        for line in f:
            if line.strip()[0] == ">":
                n_species += 1
            else:
                line = line.replace("-", "")
                naa += len(line.strip())
    return naa / n_species


def occurence_count_threshold(file, treshold):
    with open(file) as f:
        occurences = {}
        for i in range(0, treshold):
            line = f.readline()
            listLine = line.strip().split("\t")
            gene = listLine[0]
            if gene in occurences:
                occurences[gene] += 1
            else:
                occurences[gene] = 1
    return occurences


def bestGenes(file, threshold):
    occurences = occurence_count_threshold(file, threshold)
    for alignment in occurences:
        file_path = (
            f"filtered_alignments_hmmcleaner_filter_by/filtered_{alignment}.fasta"
        )
        length = len_alignment(file_path)
        occurences[alignment] = occurences[alignment] / length

    return sorted(occurences.items(), key=lambda x: x[1], reverse=True)[:5]


print(bestGenes(concat_pelican_results, 1500))
