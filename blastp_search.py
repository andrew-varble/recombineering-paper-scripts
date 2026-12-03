from Bio.Blast import NCBIWWW


#change taxon to 1280 for S. aureus only or 90964 for Staphylococcus
result_handle = NCBIWWW.qblast("blastp" ,"nr","ENTER_PROTEIN_SEQUENCE", entrez_query="txid90964[ORGN]", hitlist_size=10000, format_type = 'XML' )

# enter the name you want for the blast output file
with open("output.xml", "w") as save_file:
    blast_results = result_handle.read()
    save_file.write(blast_results)
    
save_file.close()
