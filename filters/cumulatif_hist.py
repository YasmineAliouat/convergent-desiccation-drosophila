import pandas as pd
import matplotlib.pyplot as plt


def species_per_family(count_table):
    """
    Fonction qui retourne le nombre d'espèces dans le tableau,
    """
    table=pd.read_csv(count_table, sep="\t", header=0)
    table_data=table.drop(columns=["Species"])

    nb_species=list(range(table.shape[0]+1)) #compte le nombre total d'espéces
    species_count=(table_data>0).sum(axis=0) #compte le nobre d'espèce par famille
    nb_families=len(species_count)

    percentages=[]
    for nb in nb_species:
        percentage=((species_count>=nb).sum()/nb_families)*100 #pourcentage de famille avec >= x espèces
        percentages.append(percentage)

    return nb_species, percentages

def plot_hist(nb_species, percentages):
    plt.figure(figsize=(10,5))
    plt.bar(nb_species, percentages, width=0.8)

    plt.xlabel("Nombre d'espèces")
    plt.ylabel("Pourcentage de famille")
    plt.title("Histogramme représentant le nombre d'espèces par famille")

    plt.tight_layout()
    plt.show()

def main():
    count_table="filtered_by_name.tsv"
    nb_species, percentages= species_per_family(count_table)
    plot_hist(nb_species,percentages)

if __name__=="__main__":
    main()
