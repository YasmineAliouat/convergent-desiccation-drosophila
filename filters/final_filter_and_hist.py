import pandas as pd
import matplotlib.pyplot as plt


def species_per_family(count_table):
    """
    Fonction qui retourne une liste de 0 à nombre total d'espèces dans le tableau de comptage
    ainsi qu'une liste des pourcentages de famille contenant au moins x 
    (x est entre 0 et nb_species) nombre d'espèces
    """
    table=pd.read_csv(count_table, sep="\t", header=0)
    table_data=table.drop(columns=["Species"])

    nb_species=list(range(table.shape[0]+1)) #compte le nombre total d'espèces
    species_count=(table_data>0).sum(axis=0) #compte le nombre d'espèces par famille
    nb_families=len(species_count)

    percentages=[]
    for nb in nb_species:
        percentage=((species_count>=nb).sum()/nb_families)*100 #pourcentage de famille avec >= x espèces
        percentages.append(percentage)

    return nb_species, percentages

def filter_by_nb_species(count_table, filtered_table, min_species):
    """
    Fonction qui filtre le tableau de comptage selon 
    un seuil de nombre d'espèces par famille.
    """
    table=pd.read_csv(count_table, sep="\t", header=0)
    table_data=table.drop(columns=["Species"])

    species_count=(table_data>0).sum(axis=0)
    kept_families=species_count[species_count >= min_species].index

    output_table= table[["Species"]+list(kept_families)]
    output_table.to_csv(filtered_table, sep="\t", index=False)

    return output_table



def plot_hist(count_table, output_png):
    """
    Fonction qui crée un bar plot représentant les pourcentages de familles contenant
    x nombre d'espèces.
    """
    nb_species, percentages= species_per_family(count_table)
    plt.figure(figsize=(10,5))
    plt.bar(nb_species, percentages, width=0.8)

    plt.xlabel("Nombre d'espèces")
    plt.ylabel("Pourcentage de famille")
    plt.title("Histogramme représentant le nombre d'espèces par famille")

    plt.tight_layout()
    plt.savefig(output_png)
    plt.close()

def main():
    count_table="filters/filtered_names.tsv"
    output_png="histogramme_nb_species"

    plot_hist(count_table, output_png)
    
    min_species=30
    filtered_table=f"filtered_by_{min_species}_nb_species.tsv"
    filter_by_nb_species(count_table, filtered_table, min_species)


if __name__=="__main__":
    main()
