import pandas as pd


def assemble_raw_counts(count_files, samples):
    for f, (file, name) in enumerate(zip(count_files, samples)):
        df = pd.read_table(file, comment = "#")
        if f == 0:
            final_df = df.iloc[:, [0,5,7,8,9]]
            final_df.rename(columns={df.columns[len(df.columns)-1]: name}, inplace=True)
        else:
            final_df[name] = df.iloc[:, 9]
    return final_df

df = assemble_raw_counts(snakemake.input.counts, snakemake.params.samples)
df.to_csv(snakemake.output[0], sep="\t", index=False)

