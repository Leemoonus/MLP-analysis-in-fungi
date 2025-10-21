## Importing required packages
import sys
import pandas as pd
import numpy as np
import re

import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram

df = pd.read_excel("GitHub_example_MLP.xlsx")
dict1 = {}
list1 = []

## Check the polyploidy
polyploidy = input('Polyploidy (Enter 1 for haploid or 2 for diploid): ')

## Remove the ID (organisms) from the data frame
df_without_id = df.drop(df.columns[0], axis= 1)

## Turn the numbers (microsattelite lengths) to a list (list1) and a dict (dict1)
for i in df_without_id:
    list1 = df_without_id[i].values.flatten().tolist()
    dict1[i] = list1

## make sure that the items in the dict are Tuple
for key in dict1:
    dict1[key] = tuple(dict1[key])

def merge_tuples(dict):
    for key in dict:
        print(key)
        merged_tuple = tuple(item for sublist in dict[key] for item in sublist)
        dict[key] = merged_tuple
    return dict    


if polyploidy == "2":
    merged_dict1 = {}
    it = iter(dict1.items())
    for key1, value1 in it:
        key2, value2 = next(it)
        new_key = f"{key1}_{key2}"
        new_value = (value1, value2)
        merged_dict1 [new_key] = new_value
    merged_dict = merge_tuples(merged_dict1)
elif polyploidy == "1":
    merged_dict1 = dict1
    merged_dict = merged_dict1
else:
    print('Error: Invalid input!')
    sys.exit()


merged_df = pd.DataFrame.from_dict(merged_dict1)


melted_df  = merged_df.melt(var_name= "Marker", value_name= "Length")
final_df_occurance = melted_df.groupby(['Marker', 'Length']).size().reset_index(name = "Repeats")


grouped = final_df_occurance.groupby("Marker")


frequency_list = []
for marker, grouped_df in grouped:
    list_of_repeats = []
    sum_of_numbers = 0
    for number in grouped_df["Repeats"]:
        list_of_repeats.append(number)
    sum_of_numbers = sum(list_of_repeats)
    for number in grouped_df["Repeats"]:
        allele_frequency = number / sum_of_numbers
        frequency_list.append(allele_frequency)

final_df_occurance["Frequency"] = frequency_list
print(final_df_occurance)

marker_new_name_list = []
if polyploidy == "2":
## Return back the original names
    for item in final_df_occurance["Marker"]:
        match = re.match(r"([^_]+)_", item)
        item = match.group(1)
        marker_new_name_list.append(item)
    final_df_occurance["Marker"] = marker_new_name_list




### Turn the allele frequency and the raw data to a matrix for Nei's genetic distance calulation ###

df_long = df.melt(id_vars= ["ID"], var_name = "Marker_allele", value_name= "Length")

if polyploidy == "2":
    df_long [["Marker", "Allele"]] = df_long["Marker_allele"].str.split("_", expand = True)
else:
    df_long['Marker'] = df_long["Marker_allele"]

print(df_long)
print('*******************')
merged_data = pd.merge(df_long, final_df_occurance, on=['Marker', 'Length'], how='left')
print(merged_data)


# Defining the allele Matrix #

## Creating the Marker-length column
merged_data["Marker_length"] = merged_data["Marker"] + "_" + merged_data["Length"].astype(str)


## Grouping the data to sum frequencies for diploids!
grouped_merged_data = merged_data.groupby(["ID", "Marker_length"], as_index= False)['Frequency'].sum()

## Pivot the data for creating the matrix
pivoted = grouped_merged_data.pivot(index = 'ID', columns = 'Marker_length', values = 'Frequency').reset_index()

## Checking that all columns are added
for index, row in final_df_occurance.iterrows():
    col_name = f"{row['Marker']}_{row['Length']}"
    if col_name not in pivoted.columns:
        print(col_name)

## Replace the NAs with 0
pivoted = pivoted.fillna(0)


## Remove first column of the pivoted data ='''''')
pivoted_without_id = pivoted[pivoted.columns[1:]]

## Define Nei's Distance function
def nei_distance(data):
    n_organisms = data.shape[0]
    nei_matrix = np.zeros((n_organisms,n_organisms))
    for i in range(n_organisms):
        for j in range(i, n_organisms):
            pi = data.iloc[i].values
            pj = data.iloc[j].values
            numerator = np.sum(pi*pj)
            sum_pi2 = np.sum(pi**2)
            sum_pj2 = np.sum(pj**2)
            denominator = np.sqrt(sum_pi2 * sum_pj2)
            if denominator == 0:
                I =0
            else: 
                I = numerator / denominator
            if I > 0:
                D = -np.log(I)
            else:
                D = np.inf
            print(f"O{i+1} vs O{j+1}: num = {numerator}, deno = {denominator}, I = {I}, D = {D}")
            nei_matrix[i, j] = D
            nei_matrix[j, i] = D
    return nei_matrix


final_nei_matrix = pd.DataFrame(nei_distance(pivoted_without_id), index= pivoted["ID"], columns= pivoted["ID"])



## Handle the infinite numbers
max_distance = np.max(final_nei_matrix[np.isfinite(final_nei_matrix)])
final_nei_matrix[np.isinf(final_nei_matrix)] = max_distance* 1.5


distnace_upgma = np.array(final_nei_matrix)
Z = linkage(distnace_upgma, method = "average")
plt.figure(figsize=(10, 7))
dendrogram(Z, labels= final_nei_matrix.index, orientation= "left")
plt.title("UPGMA Tree")
plt.xlabel('Distances')
plt.ylabel('Organisms')
plt.show()
print("done")
