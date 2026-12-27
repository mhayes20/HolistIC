import sys
import os.path
from os import path
import networkx as nx
from networkx import find_cliques
import matplotlib.pyplot as plt
from math import floor
import csv
import re
import networkx
from rpy2 import robjects
from rpy2.robjects.vectors import StrVector

__version__ = "0.1.0"

chrs = ['chr1', 'chr10','chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr2', 'chr20', 'chr21', 'chr22', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chrX', 'chrY']

firstChr = "chr1"
lastChr = "chrY"

g = nx.Graph()
pos=nx.spring_layout(g)

dmCounter = 1
DMF_dict = {}

if(len(sys.argv) not in (5, 6)):
	print("HolistIC version " + __version__)
	print ("Usage: python holistic.py <in.amplicons.bed> <in.gothic.csv> <float: q-value threshold> <autosomes only Y|N> [int: window size]")
	print("\t\tin.amplicons.bed:      BED file containing coordinates of identified eccDNA segments (amplicons). \n\t\tColumn 4 should uniquely identify the contig to which the amplicon belongs.")
	print("\t\tin.gothic.csv:         CSV file containing GOTHiChicup output dumped from R data frame.")
	print("\t\tq-value threshold:     Count interaction as significant if q-value is less than or equal this value. Recommended: 0.05).")
	print("\t\tautosomes?:            If Y, HolistIC will look for interactions on the whole genome including X and Y chromosomes.") 
	print("\t\twindow size:           (Optional) Bin size, in base pairs, of the GOTHiC data. Must match the resolution used to run GOTHiChicup. Default: 200000.")
	sys.exit(0)


myfile = sys.argv[1]
 
myGothFile = sys.argv[2]
qthresh = float(sys.argv[3])
auto = sys.argv[4]

#Bin size (in base pairs) of the GOTHiC data
window_size = 200000
if(len(sys.argv) == 6):
	try:
		window_size = int(sys.argv[5])
	except ValueError:
		window_size = 0
	if(window_size <= 0):
		sys.exit("ERROR: invalid window size '" + sys.argv[5] + "'. It must be a positive whole number of base pairs, without commas or units (e.g. 200000 for 200 kb bins).")

#Check if output file exists. Delete if so.
if path.exists(myfile + ".disambig.bed"):
        os.remove(myfile + ".disambig.bed")

if (auto == "Y"):
	chrs = ['chr1', 'chr10','chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr2', 'chr20', 'chr21', 'chr22', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9']
	firstChr = "chr1"
	lastChr = "chr9"

dmfinder_data = []
goth_data = []
rb = 0
lb = 0

def checkWindowSize():
	#Stops the program if window_size does not match the bin size of the GOTHiC data.
	#Bin start positions are multiples of the bin size, so their greatest common divisor reveals the bin size.
	unique_starts = robjects.r('function(a, b) { x <- unique(c(a, b)); x[!is.na(x) & x > 0] }')
	starts = list(unique_starts(goth_data[1], goth_data[3]))

	bin_size = 0
	for s in starts:
		while(s):	#Euclid's algorithm (math.gcd is not available in Python 2)
			bin_size, s = s, bin_size % s

	if(bin_size == 0 or bin_size == window_size):
		return

	misaligned = [s for s in starts if s % window_size != 0]

	#With only a few distinct bins, the divisor can be a multiple of the true bin size by chance, so don't reject the file
	if(not misaligned and len(starts) < 20):
		print("WARNING: could not confirm that the window size (" + str(window_size) + " bp) matches the bin size of " + myGothFile + " because the file has too few distinct bins. Please check that it is the resolution used to run GOTHiChicup.")
		return

	msg = "ERROR: the window size does not match the GOTHiC input file.\n"
	msg += "  GOTHiC file:                     " + myGothFile + "\n"
	msg += "  Window size used:                " + str(window_size) + " bp" + (" (default)" if len(sys.argv) == 5 else "") + "\n"
	msg += "  Bin size detected from the file: " + str(bin_size) + " bp\n"
	if(misaligned):
		msg += "  Problem: bin start positions should all be multiples of the window size, but " + str(len(misaligned)) + " of " + str(len(starts)) + " distinct positions are not (e.g. " + str(misaligned[0]) + ").\n"
	else:
		msg += "  Problem: the bins in the file are larger than the window size, so interactions could be missed.\n"
	msg += "The window size must equal the resolution (in base pairs) used to run GOTHiChicup.\n"
	if(bin_size >= 1000):
		msg += "To fix this, set the window size (last argument) to the detected bin size:\n"
		msg += "  python holistic.py " + " ".join(sys.argv[1:5]) + " " + str(bin_size)
	else:
		msg += "The detected bin size is unusually small, so the file may not contain evenly binned data. Check that columns 2 and 4 hold bin start positions."
	sys.exit(msg)

def importGothic():
	read_delim = robjects.r('read.delim')
	global goth_data
	global firstChr
	global lastChr
	goth_data = read_delim(myGothFile, header=False, sep=" ", stringsAsFactors = False)
	colnames = robjects.r('colnames')
	as_integer = robjects.r('as.integer')
	as_numeric = robjects.r('as.numeric')
	match = robjects.r.match
	
	goth_data.colnames = robjects.StrVector(['chrA','chrAstart','chrB','chrBstart','regArel','regBrel','prob','expected','readCount','pvalue','qvalue','logObsExp'])	
	my_col = match('chrAstart', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_integer(goth_data[my_col - 1])
	my_col = match('chrBstart', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_integer(goth_data[my_col - 1])
	#Here: convert position columns to integer
	checkWindowSize()
	 
	my_col = match('regArel', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])
	
	my_col = match('regBrel', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])

	my_col = match('prob', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])
	
	my_col = match('expected',goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])

	my_col = match('readCount', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_integer(goth_data[my_col - 1])
	
	my_col = match('pvalue', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])

	my_col = match('qvalue', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])

	my_col = match('logObsExp', goth_data.colnames)[0]
	goth_data[my_col - 1] = as_numeric(goth_data[my_col - 1])
    	
	firstChr = goth_data[0][0]
	lastChr = goth_data[0][len(goth_data[:][0])-1]

def countDM_DMFinder():
	#This function reads in the DMFinder output file and creates a dictionary where the keys are DM[ID integer] and the values are lists of DM amplicons and their coordinates

	colnames = robjects.r('colnames')
	#c = robjects.r('c')
	read_delim = robjects.r('read.delim')
	as_integer = robjects.r('as.integer')
	match = robjects.r.match
	global dmfinder_data
	dmfinder_data = read_delim(myfile, header=False, sep="\t", stringsAsFactors = False)

	dmfinder_data.colnames = robjects.StrVector(['chr','start','end','index', 'type'])
	my_col = match('start', dmfinder_data.colnames)[0]

	dmfinder_data[my_col - 1] = as_integer(dmfinder_data[my_col - 1])
	my_col = match('end', dmfinder_data.colnames)[0]
	dmfinder_data[my_col - 1] = as_integer(dmfinder_data[my_col - 1])
	
def bSearchFirstBin(position, start, end):
	
	global goth_data
	global window_size
        
	if(start >= end):
		print ("ERROR in bSearchFirstBin: value not found\n")
		return -1

	mid = int((end + start) // 2)

	target = position - (position % window_size)
	
	if(goth_data[1][mid] == target and goth_data[1][mid-1] != target):
		return mid
	elif(goth_data[1][mid] < target):
		return bSearchFirstBin(position, mid+1, end)
	else:
		return bSearchFirstBin(position, start, mid)
	
def bSearchChr(chr1, chr2, start, end):
	#Function performs a binary search, but the search key is the boundary of the two chromosomes

	global goth_data

	if(start >= end):
		return -1	#ERROR: boundary not found

	mid = int((end + start) // 2)

	if(goth_data[0][mid] == chr1 and goth_data[0][mid+1] == chr2):
		return mid
	elif(goth_data[0][mid] <= chr1):
		return bSearchChr(chr1,chr2,mid+1,end)
	else:
		return bSearchChr(chr1,chr2,start,mid)
	
	
def chromBinSearch2(chromosome):
        #Search gothic data for the start and end position of the given chromosome
	global chrs
	global firstChr
	global lastChr
	global goth_data
        
        

	pos = chrs.index(chromosome)    #Get position in master chr list of the desired chromosome
	if chromosome == firstChr:
		#If first chromosome in the master list, then it is the first chromosome in the records so zero is its index
		lb = 0
		rb = bSearchChr(chrs[pos], chrs[pos+1], 0, len(goth_data[0][:])-1)                                
		if rb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos] + " and " + chrs[pos+1] + "\n")

	elif chromosome == lastChr:     #Same as above but for the last record
		rb = len(goth_data[0][:]) - 1
		lb = bSearchChr(chrs[pos-1], chrs[pos], 0, len(goth_data[0][:])-1)
	
		if lb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos-1] + " and " + chrs[pos] + "\n")
	else:
		#chromosome is somewhere in the middle so we have to search for its boundaries using two binary searches
                #Find first boundary    

		lb = bSearchChr(chrs[pos-1], chrs[pos], 0, len(goth_data[0][:])-1)
	
		if lb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos-1] + " and " + chrs[pos] + "\n")

		rb = bSearchChr(chrs[pos], chrs[pos+1], 0, len(goth_data[0][:])-1)
		if rb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos] + " and " + chrs[pos+1] + "\n")

	lb = lb + 2
	rb = rb + 2
        
	return (lb, rb)


def chromBinSearch(chromosome):
	#Search gothic data for the start and end position of the given chromosome
	global chrs
	global firstChr
	global lastChr
	global goth_data
	global lb
	global rb	

	pos = chrs.index(chromosome)	#Get position in master chr list of the desired chromosome
	
	if chromosome == firstChr:	
		#If first chromosome in the master list, then it is the first chromosome in the records so zero is its index
		lb = 0 
		rb = bSearchChr(chrs[pos], chrs[pos+1], 0, len(goth_data[0][:])-1) 				
		if rb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos] + " and " + chrs[pos+1] + "\n")		
	
	elif chromosome == lastChr:	#Same as above but for the last record
		rb = len(goth_data[0][:]) - 1
		lb = bSearchChr(chrs[pos-1], chrs[pos], 0, len(goth_data[0][:])-1)
		if lb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos-1] + " and " + chrs[pos] + "\n")
	else:				
		#chromosome is somewhere in the middle so we have to search for its boundaries using two binary searches
		#Find first boundary	
			
		lb = bSearchChr(chrs[pos-1], chrs[pos], 0, len(goth_data[0][:])-1)
	
		if lb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos-1] + " and " + chrs[pos] + "\n")
		

		rb = bSearchChr(chrs[pos], chrs[pos+1], 0, len(goth_data[0][:])-1)  
		
		if rb == -1:
			exit("No boundary found in GOTHiC data between chromosome " + chrs[pos] + " and " + chrs[pos+1] + "\n")



def buildGraph():
	#This function builds the interaction graph
	#First, create a vertex for each DM amplicon in the dmfinder_data dataframe
	dmID = 1
	
	global window_size 	

	global l
	global goth_data	
	global qthresh	
	global g	

	l = set(list(dmfinder_data[:][3]))

		
	for idx in l:
		for i in range(0, len(dmfinder_data[0][:])-1):
		
			for j in range(i + 1, len(dmfinder_data[0][:])):
				#Here: we are checking if there is heightened interaction between all pairs of amplicons in a DM		
				if dmfinder_data[3][i] == idx and dmfinder_data[3][j] == idx:				
					chromBinSearch(dmfinder_data[0][i])
					
					
					for k in range(lb, rb):
					
						if goth_data[1][k] < dmfinder_data[2][i] and goth_data[1][k] + window_size > dmfinder_data[1][i] and goth_data[3][k] < dmfinder_data[2][j] and goth_data[3][k] + window_size > dmfinder_data[1][j] and goth_data[10][k] <= qthresh and dmfinder_data[0][i] <= dmfinder_data[0][j] and goth_data[0][k] == dmfinder_data[0][i] and goth_data[2][k] == dmfinder_data[0][j]:
							
							u = dmfinder_data[0][i] + "\n" + str(dmfinder_data[1][i]) + "\n" + str(dmfinder_data[2][i])
							v = dmfinder_data[0][j] + "\n" + str(dmfinder_data[1][j]) + "\n" + str(dmfinder_data[2][j])
							g.add_edge(u,v)
							
							print ("HIC Interaction found between " + dmfinder_data[0][i] + ":" + str(dmfinder_data[1][i]) + "-" + str(dmfinder_data[2][i]) + " and " + dmfinder_data[0][j] + ":" + str(dmfinder_data[1][j]) + "-" + str(dmfinder_data[2][j]))
							break
					if dmfinder_data[0][i] > dmfinder_data[0][j]: #Same thing but now check for other interacting region if chr_i is lex. > chr_j. This is a quirk of how Gothic data is organized
							#Find bounding regions for other chromosome
						(lb_j, rb_j) = chromBinSearch2(dmfinder_data[0][j])	
						if(bSearchFirstBin(dmfinder_data[1][j], lb_j, rb_j) != -1):	#Search was successful
							
							for k in range(lb_j, rb_j):
		                                                
								if goth_data[1][k] < dmfinder_data[2][j] and goth_data[1][k] + window_size > dmfinder_data[1][j] and goth_data[3][k] < dmfinder_data[2][i] and goth_data[3][k] + window_size > dmfinder_data[1][i] and goth_data[10][k] <= qthresh and goth_data[0][k] == dmfinder_data[0][i] and goth_data[2][k] == dmfinder_data[0][j]:
									u = dmfinder_data[0][i] + "\n" + str(dmfinder_data[1][i]) + "\n" + str(dmfinder_data[2][i])
									v = dmfinder_data[0][j] + "\n" + str(dmfinder_data[1][j]) + "\n" + str(dmfinder_data[2][j])
									g.add_edge(u,v)
									print ("HIC Interaction found between " + dmfinder_data[0][i] + ":" + str(dmfinder_data[1][i]) + "-" + str(dmfinder_data[2][i]) + " and " + dmfinder_data[0][j] + ":" + str(dmfinder_data[1][j]) + "-" + str(dmfinder_data[2][j]))
									
									break

					
				else:
					break	#Don't test pairwise interaction if amplicon belongs to separate predicted DM 
		
		plt.figure(figsize=(12,12))
		
		pos = nx.spring_layout(g)
		nx.draw_networkx(g, pos, with_labels = True, font_size = 12)
		
		plt.savefig(myfile + "." + idx + ".png") # save as png
	
		print ("Max clique graph file written to " + myfile + "." + idx + ".png")
		print ("Finding maximal cliques...")
		findCliques(g)
		g.clear()
		

def findCliques(g):
	global dmCounter
	line = ""

	#if path.exists(myfile + ".disambig.bed"):
	#	os.remove(myfile + ".disambig.bed")

	f = open(myfile + ".disambig.bed", 'a+')
	for D in list(find_cliques(g)):	
		for d in D:
			x = re.split('\n', d)
			f.write(x[0] + "\t" + x[1] + "\t" + x[2] + "\t" + "DM" + str(dmCounter) + "\n")	
		dmCounter += 1
	
	f.close()

print ("Importing BED file...")
countDM_DMFinder() #DMFinder output is exported to this list
l = list (dmfinder_data[3][:])
indices = (set(l))

print ("Importing GOTHiC CSV file...\n")
importGothic()
buildGraph()

print("Output BED file is " + myfile + ".disambig.bed")

