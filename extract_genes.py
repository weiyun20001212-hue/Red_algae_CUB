from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def extract_gene_sequences(gb_file, output_fasta):

    non_atg_genes = []
    gene_records = []


    with open(gb_file, "r") as gb_handle:
        for record in SeqIO.parse(gb_handle, "genbank"):
            for feature in record.features:
                if feature.type == "CDS":
                    gene_name = feature.qualifiers.get("gene", [""])[0]

                    gene_seq = feature.extract(record.seq)


                    if not str(gene_seq).upper().startswith("ATG"):
                        non_atg_genes.append(gene_name)


                    gene_record = SeqRecord(gene_seq, id=gene_name, description="")
                    gene_records.append(gene_record)


    SeqIO.write(gene_records, output_fasta, "fasta")


    total_genes = len(gene_records)
    print(f"共提取到 {total_genes} 个基因序列。")


    if non_atg_genes:
        print("非ATG起始的基因有：" + ", ".join(non_atg_genes))
    else:
        print("所有基因均以ATG起始。")

    print(f"结果已保存到 {output_fasta}")


if __name__ == "__main__":
    gb_file = r"C:\Users\22733\Desktop\BS\2025年\X.gb"
    output_fasta = r"C:\Users\22733\Desktop\BS\2025\X.fasta"

    extract_gene_sequences(gb_file, output_fasta)
