import matplotlib.pyplot as plt
import numpy as np
import filter_by_presence_rate as fl

def presence_rate_hist(input_file:str):
  
    #Affiche un histogramme de taux de présence des génes par famille par espèce
    
    _,presence_rate=fl.genes_presence_rate(input_file)

    plt.figure(figsize=(8,5))
    plt.hist(presence_rate, bins=20, color='green', edgecolor='black')
    plt.title("Taux de présence de génes dans les familles")
    plt.xlabel("Proportion d'espèces contenant la famille")
    plt.ylabel("Nombre de familles")
    plt.grid(axis='y', linestyle='--', alpha=0.7)
    plt.show()

def simple_stats(input_file):
    _,presence_rate=fl.genes_presence_rate(input_file)
    print("Moyenne: " ,np.mean(presence_rate))
    print("Médiane: " ,np.median(presence_rate))
    print("Minimum: " ,np.min(presence_rate))
    print("Maximum: " ,np.max(presence_rate))




presence_rate_hist("codes/results.tsv")
simple_stats("codes/results.tsv")