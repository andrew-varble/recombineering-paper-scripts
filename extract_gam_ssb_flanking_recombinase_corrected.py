# -----------------------------------------------------------------------------
# Before running, replace the two placeholder values that appear throughout
# the file:
#
#   Entrez.email   = "YOUR_NCBI_EMAIL"
#   Entrez.api_key = "YOUR_NCBI_API_KEY"
#
# Both assignments are repeated several times in the code below; every
# occurrence must be filled in.
# -----------------------------------------------------------------------------

from Bio.Blast import NCBIXML
from Bio import Entrez
counter = 0
# enter the name you want for the output file
output = open('output.txt', 'w')
output.write(
    "evalue of recombinase blast" + "\t" + "assembly accession" + "\t" + "gam protein ID" + "\t" + "number of accession for gam family" + "\t" + "gam name" + "\t" + "gam aa seq" + "\t" + "recombinase protein ID" + "\t" + "number of accession for recomb family" + "\t" + "recombinase name" + "\t" + "recombinase aa seq" + "\t" + "ssb protein ID" + "\t" + "number of accession for ssb family" + "\t" + " ssb name" + "\t" + " ssb aa seq" + "\n")

###### open the results of the blast xml file and get the protein family accession number and e-value#######
# create a dictionary to store protein ID and e-value
proteinID_evalue_dict = {}

# enter the name of the blast xml file to read
blast = open("blast_results.xml", "r")
blast_records = NCBIXML.parse(blast)
for record in blast_records:
    for align in record.alignments:

        for hsp in align.hsps:
            proteinID_evalue_dict[str(align.accession)] = str(hsp.expect)

            ###### parse through the dictionary of protein family and get a nucleotide accession number and get the aa of the gam and ssb#######

# parse through dictionary and get nucleotide accession number and the direction in which the gene is in the nucleotide seq
for proteinID, evalue in proteinID_evalue_dict.items():
    counter += 1
    print (counter)
    Entrez.email = "YOUR_NCBI_EMAIL"
    Entrez.api_key = "YOUR_NCBI_API_KEY"
    handle = Entrez.efetch(db="protein", id=proteinID, rettype="ipg", retmode="text")

    # assign results of fetch to lines
    lines = handle.readlines()

    # split the second line of the results into its elements by tab and save it as a list in a variable
    elements_inline2 = (lines[1].split("\t"))

    # assign the accession number of the assembly for the second line of results to the variable
    try:
        assembly_accession = str(elements_inline2[2])

    except IndexError:
        print ("IndexError 1")
        continue

    # assign whether the recombinase gene is on the top strand "+" or the reverse complement "-" for the second line of results to the variable
    try:
        direction = str(elements_inline2[5])

    except IndexError :
        print ("IndexError 2")
        continue

    # assign the protein ID for the recombinase associated with that association number because sometimes within one family the different accession number have different code for the same gam
    proteinID_2 = str(elements_inline2[6])

    # calculate the number of genomes or accession numbers for the recombinase family
    recombinase_number = 0
    for line in lines:
        recombinase_number += 1

    # because the first line is just a header and not an accession entry
    recombinase_number = recombinase_number- 1

    # get the gam and ssb info if the recombinase gene is in the forward direction
    if direction == "+":

        Entrez.email = "YOUR_NCBI_EMAIL"
        Entrez.api_key = "YOUR_NCBI_API_KEY"
        handle = Entrez.efetch(db="nuccore", id=assembly_accession, rettype="fasta_cds_aa", retmode="text")

        lines = handle.readlines()


        # parse through each line of text
        for line in lines:

            # tries to find the accession number of the protein in each line
            search_result = line.find(proteinID_2)

            # If found
            if search_result != -1:

                gam_aa_seq = ""
                gam_name = ""
                gam_proID = ""

                recomb_aa_seq = ""
                recomb_name = ""
                recomb_proID = ""

                ssb_aa_seq = ""
                ssb_name = ""
                ssb_proID = ""

                # this is to extract what the protein is annotated as
                recomb_name_position = line.find("protein=")
                partial_recomb_name = line[recomb_name_position + 8:]
                recomb_name = partial_recomb_name.partition("]")[0]

                # find what is the recombinase protein ID
                recomb_proID_position = line.find("protein_id=")
                partial_recomb_proID = line[recomb_proID_position + 11:]
                recomb_proID = partial_recomb_proID.partition("]")[0]

                # gets the position in the list of lines where the accession was found
                position_in_list = lines.index(line)

                # make a new list that starts with the line right after the accession number found (which is the first line of aa for the recombinase)
                truncated_list = lines[position_in_list + 1:]

                # make a new list which is from the beginning of the results to the recombinase accession number which will be used to parse in the other direction because the gam lies upstream of the recombinase so we need to go
                # backward to find the gam aa seq.
                reverse_truncated_list = lines[:position_in_list]

                # creates a counter
                skip = 0
                # parse through the list to finish the recombinase sequence and then find the ssb
                for line_truncated in truncated_list:
                    # as long as the first character in the line is not > it will remove the \n at the end of the line and stitch it together in recomb_aa_seq
                    if line_truncated[0] != ">" and skip == 0:

                        recomb_aa_seq += str(line_truncated.rstrip('\n'))

                    elif line_truncated[0] == ">" and skip == 0:
                        skip = 1

                        # find what is the ssb annotated as
                        ssb_name_position = line_truncated.find("protein=")
                        partial_ssb_name = line_truncated[ssb_name_position + 8:]
                        ssb_name = partial_ssb_name.partition("]")[0]

                        # find what is the ssb protein ID
                        ssb_proID_position = line_truncated.find("protein_id=")
                        partial_ssb_proID = line_truncated[ssb_proID_position + 11:]
                        ssb_proID = partial_ssb_proID.partition("]")[0]

                    elif line_truncated[0] != ">" and skip == 1:
                        ssb_aa_seq += str(line_truncated.rstrip('\n'))



                    elif line_truncated[0] == ">" and skip == 1:

                        break

                ## go through the reverse direction to find gam sequence before the recombinase
                skip = 0
                for reverse_line in reverse_truncated_list[::-1]:
                    if reverse_line[0] != ">" and skip == 0:

                        gam_aa_seq = str(reverse_line.rstrip('\n')) + gam_aa_seq

                    elif reverse_line[0] == ">" and skip == 0:
                        skip = 1
                        # find what is the gam annotated as
                        gam_name_position = reverse_line.find("protein=")
                        partial_gam_name = reverse_line[gam_name_position + 8:]
                        gam_name = partial_gam_name.partition("]")[0]

                        # find what is the gam protein ID
                        gam_proID_position = reverse_line.find("protein_id=")
                        partial_gam_proID = reverse_line[gam_proID_position + 11:]
                        gam_proID = partial_gam_proID.partition("]")[0]

                    else:
                        break

                number_accession = 0
                if gam_proID != "":
                    # to get the number of accession for the gam family
                    Entrez.email = "YOUR_NCBI_EMAIL"
                    Entrez.api_key = "YOUR_NCBI_API_KEY"
                    handle1 = Entrez.efetch(db="protein", id=gam_proID, rettype="ipg", retmode="text")

                    # assign results of fetch to lines
                    lines1 = handle1.readlines()
                    for line1 in lines1:
                        number_accession += 1

                    # because first line is a header and not an accession number
                    number_accession = number_accession - 1

                else:
                    pass

                ssb_number = 0
                if ssb_proID != "":
                    # to get the number of accession for the ssb family
                    Entrez.email = "YOUR_NCBI_EMAIL"
                    Entrez.api_key = "YOUR_NCBI_API_KEY"
                    handle2 = Entrez.efetch(db="protein", id=ssb_proID, rettype="ipg", retmode="text")

                    # assign results of fetch to lines
                    lines2 = handle2.readlines()
                    for line2 in lines2:
                        ssb_number += 1

                    # because first line is a header and not an accession number
                    ssb_number = ssb_number - 1

                else:
                    pass

                output.write(str(evalue) + "\t" + str(assembly_accession) + "\t" + str(gam_proID) + "\t" + str(
                    number_accession) + "\t" + str(gam_name) + "\t" + str(gam_aa_seq) + "\t" + str(
                    recomb_proID) + "\t" + str(recombinase_number) + "\t" + str(recomb_name) + "\t" + str(
                    recomb_aa_seq) + "\t" + str(ssb_proID) + "\t" + str(ssb_number) + "\t" + str(ssb_name) + "\t" + str(
                    ssb_aa_seq) + "\n")

        else:
            pass

    # get the gam and ssb info if the recombinase gene is in the reverse complement direction
    if direction == "-":
        Entrez.email = "YOUR_NCBI_EMAIL"
        Entrez.api_key = "YOUR_NCBI_API_KEY"
        handle = Entrez.efetch(db="nuccore", id=assembly_accession, rettype="fasta_cds_aa", retmode="text")

        lines = handle.readlines()


        # parse through each line of text
        for line in lines:

            # tries to find the accession number of protein in each line
            search_result = line.find(proteinID_2)

            # If found
            if search_result != -1:

                gam_aa_seq = ""
                gam_name = ""
                gam_proID = ""

                recomb_aa_seq = ""
                recomb_name = ""
                recomb_proID = ""

                ssb_aa_seq = ""
                ssb_name = ""
                ssb_proID = ""

                # this is to extract what the protein is annotated as
                recomb_name_position = line.find("protein=")
                partial_recomb_name = line[recomb_name_position + 8:]
                recomb_name = partial_recomb_name.partition("]")[0]

                # find what is the recombinase protein ID
                recomb_proID_position = line.find("protein_id=")
                partial_recomb_proID = line[recomb_proID_position + 11:]
                recomb_proID = partial_recomb_proID.partition("]")[0]

                # gets the position in the list of lines where the accession was found
                position_in_list = lines.index(line)

                # make a new list that starts with the line right after the accession number found (which is the first line of aa for the recombinase)
                truncated_list = lines[position_in_list + 1:]

                # make a new list which is from the beginning of the results to the recombinase accession number which will be used to parse in the other direction because on the reverse complement strand the ssb comes earlier in the file so we need to go
                # backward to find the ssb aa seq.
                reverse_truncated_list = lines[:position_in_list]

                # creates a counter
                skip = 0
                # parse through the list to finish the recombinase sequence and then find the gam
                for line_truncated in truncated_list:
                    # as long as the first character in the line is not > it will remove the \n at the end of the line and stitch it together in recomb_aa_seq
                    if line_truncated[0] != ">" and skip == 0:

                        recomb_aa_seq += str(line_truncated.rstrip('\n'))

                    elif line_truncated[0] == ">" and skip == 0:
                        skip = 1

                        # find what is the gam annotated as
                        gam_name_position = line_truncated.find("protein=")
                        partial_gam_name = line_truncated[gam_name_position + 8:]
                        gam_name = partial_gam_name.partition("]")[0]

                        # find what is the gam protein ID
                        gam_proID_position = line_truncated.find("protein_id=")
                        partial_gam_proID = line_truncated[gam_proID_position + 11:]
                        gam_proID = partial_gam_proID.partition("]")[0]

                    elif line_truncated[0] != ">" and skip == 1:
                        gam_aa_seq += str(line_truncated.rstrip('\n'))



                    elif line_truncated[0] == ">" and skip == 1:

                        break

                skip = 0
                for reverse_line in reverse_truncated_list[::-1]:
                    if reverse_line[0] != ">" and skip == 0:

                        ssb_aa_seq = str(reverse_line.rstrip('\n')) + ssb_aa_seq

                    elif reverse_line[0] == ">" and skip == 0:
                        skip = 1
                        # find what is the ssb annotated as
                        ssb_name_position = reverse_line.find("protein=")
                        partial_ssb_name = reverse_line[ssb_name_position + 8:]
                        ssb_name = partial_ssb_name.partition("]")[0]

                        # find what is the ssb protein ID
                        ssb_proID_position = reverse_line.find("protein_id=")
                        partial_ssb_proID = reverse_line[ssb_proID_position + 11:]
                        ssb_proID = partial_ssb_proID.partition("]")[0]

                    else:
                        break
                        # to get the number of accession for the gam family

                number_accession = 0

                # this if-statement is because sometimes there is no gam next to the recombinase
                if gam_proID != "":
                    Entrez.email = "YOUR_NCBI_EMAIL"
                    Entrez.api_key = "YOUR_NCBI_API_KEY"
                    handle1 = Entrez.efetch(db="protein", id=gam_proID, rettype="ipg", retmode="text")

                    # assign results of fetch to lines
                    lines1 = handle1.readlines()
                    for line1 in lines1:
                        number_accession += 1

                    # because first line is a header and not an accession number
                    number_accession = number_accession - 1

                else:
                    pass

                ssb_number = 0
                if ssb_proID != "":
                    # to get the number of accession for the ssb family
                    Entrez.email = "YOUR_NCBI_EMAIL"
                    Entrez.api_key = "YOUR_NCBI_API_KEY"
                    handle2 = Entrez.efetch(db="protein", id=ssb_proID, rettype="ipg", retmode="text")

                    # assign results of fetch to lines
                    lines2 = handle2.readlines()
                    for line2 in lines2:
                        ssb_number += 1

                    # because first line is a header and not an accession number
                    ssb_number = ssb_number - 1

                else:
                    pass

                output.write(str(evalue) + "\t" + str(assembly_accession) + "\t" + str(gam_proID) + "\t" + str(
                    number_accession) + "\t" + str(gam_name) + "\t" + str(gam_aa_seq) + "\t" + str(
                    recomb_proID) + "\t" + str(recombinase_number) + "\t" + str(recomb_name) + "\t" + str(
                    recomb_aa_seq) + "\t" + str(ssb_proID) + "\t" + str(ssb_number) + "\t" + str(ssb_name) + "\t" + str(
                    ssb_aa_seq) + "\n")
        else:
            pass

output.close()