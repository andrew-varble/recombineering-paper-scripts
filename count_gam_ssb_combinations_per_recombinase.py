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


from Bio import Entrez

def combination_finder(proteinIDname,output_file_name ):

    # to write output file
    txtfile = open (output_file_name, 'w')
    txtfile.write("count"+ "\t" +"one assembnly number example"+ "\t" +"gam family ID" +"\t" + "gam_aa_seq"+ "\t" + "aa length" + "\t"+ "ssb family ID" +"\t"+ "ssb_aa_seq"+ "\t" + "ssb length" + "\n")

    # recombinase protein family ID being investigated
    proteinID=proteinIDname

    Entrez.email = "YOUR_NCBI_EMAIL"
    Entrez.api_key = "YOUR_NCBI_API_KEY"
    handle = Entrez.efetch(db="protein", id=proteinID, rettype="ipg", retmode="text")

    # assign results of fetch to lines
    lines_initial = handle.readlines()

    # removes the first item in the list which is just the header
    lines_initial =  lines_initial[1:]


    # create empty dictionary which is going to store every unique combo of gam and SSB with how many times the combo was seen
    combo_count={ }

    ok_number = 0

    # go through every line from the Entrez fetch from the protein family database, each line is a genome info
    for entry in lines_initial:
        ok_number = ok_number + 1
        print (ok_number)

        # split each item in the list into its elements by tab
        elements_inline=(entry.split("\t"))

        # gets the third element in the item which is the accession number
        try:
            assembly_accession = str(elements_inline[2])

        except IndexError:
            print ("indexerror")
            continue
        # gets the sixth element of the item which is the direction of the gene
        direction = str(elements_inline[5])

        # for some weird reason sometimes in the same family the protein ID is not the same.
        protein_ID_2 = str(elements_inline[6])

        if direction == "+":
            Entrez.email = "YOUR_NCBI_EMAIL"
            Entrez.api_key = "YOUR_NCBI_API_KEY"
            handle = Entrez.efetch(db="nuccore", id=assembly_accession, rettype="fasta_cds_aa", retmode="text")

            lines = handle.readlines()

            gam_aa_seq = ""
            gam_name = ""
            gam_proID = ""

            recomb_aa_seq = ""
            recomb_name = ""
            recomb_proID = ""

            ssb_aa_seq = ""
            ssb_name = ""
            ssb_proID = ""

            # parse through each line of text
            for line in lines:

                # tries to find the accession number of the protein in each line
                search_result = line.find(protein_ID_2)

                # If found
                if search_result != -1:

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

                    gam_ssb_seq = (gam_aa_seq, ssb_aa_seq)

                    if gam_ssb_seq in combo_count:
                        count = combo_count[gam_ssb_seq][1] + 1
                        combo_count[gam_ssb_seq] = (assembly_accession, count, gam_proID, ssb_proID)
                    else:
                        combo_count[gam_ssb_seq] = (assembly_accession, 1, gam_proID, ssb_proID)



        # get the gam and ssb info if the recombinase gene is in the reverse complement direction
        elif direction == "-":
            Entrez.email = "YOUR_NCBI_EMAIL"
            Entrez.api_key = "YOUR_NCBI_API_KEY"
            handle = Entrez.efetch(db="nuccore", id=assembly_accession, rettype="fasta_cds_aa", retmode="text")

            lines = handle.readlines()

            gam_aa_seq = ""
            gam_name = ""
            gam_proID = ""

            recomb_aa_seq = ""
            recomb_name = ""
            recomb_proID = ""

            ssb_aa_seq = ""
            ssb_name = ""
            ssb_proID = ""

            # parse through each line of text
            for line in lines:

                # tries to find the accession number of protein in each line
                search_result = line.find(protein_ID_2)

                # If found
                if search_result != -1:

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

                    gam_ssb_seq = (gam_aa_seq, ssb_aa_seq)

                    if gam_ssb_seq in combo_count:
                        count  = combo_count[gam_ssb_seq][1] +1
                        combo_count[gam_ssb_seq] =  (assembly_accession, count,gam_proID ,ssb_proID)
                    else:
                        combo_count[gam_ssb_seq] = (assembly_accession, 1,gam_proID ,ssb_proID)


        else:
            print("No + or -")





    for key, value in combo_count.items():
        gam = key[0]
        ssb = key[1]
        assembly_accession_2 = value[0]
        count = value[1]
        gam_name_ID = value[2]
        ssb_name_ID = value [3]
        length_gam = len(gam)
        length_ssb = len(ssb)
        txtfile.write(str(count)+ "\t"+str(assembly_accession_2)+"\t" +str(gam_name_ID)+ "\t" +str(gam) +"\t" + str(length_gam) + "\t" + str(ssb_name_ID) + "\t" + str(ssb) + "\t" + str(length_ssb) + "\n")


    txtfile.close()



# enter the recombinase protein ID and the name you want for the output file
combination_finder("PROTEIN_ID", "output.txt")
print ('done')

