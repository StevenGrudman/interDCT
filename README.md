NAME
interDCT (interface Definition from Clustered Templates)

SYNOPSIS
IgSF interface prediction method based on evolutionary profiles derived from a mutual information-based approach

REQUIREMENTS:
This program was tested using an Ubuntu 22.04 operating system 
modeller (Tested with version 10.2)
naccess (Tested with version 2.1.1)
zdock (Tested with version 3.0.2) 
clustalw (Tested with version 2.1)
cd-hit (Tested with version 4.8.1)
psiblast (Tested with versions 2.12 and 2.13) 
python3 (Tested with version 3.10.6)
python2 (Tested with version 2.7.18)
perl (Tested with version 5.34.0)
bash (Tested with version 5.1.16)
c++ (Tested with version 11.3.0)
parallel: Download from here: https://www.gnu.org/software/parallel/parallel_tutorial.html 
Download the nr90 database located here: https://www.fiserlab.org/our_programs.htm 
Also ensure numpy is installed for python2. Can use the following commands:
        sudo apt install python-pip
        python2 -c "import numpy; print('NumPy OK')" || pip2 install --user numpy)

EXAMPLE
All files provided for one example, A6NFU0.A (FAM187A)

CONFIGURATION
0) Download the required programs above and edit 'pathsAndExecutables.txt' to your correct paths and executables. 
1) Populate 'queries.txt' with your query names (Name.chain) (Ex. A6NFU0.A). First 6 characters of query names must be unique (Ex. Cannot have both CEACAM3.A and CEACAM5.A).
2) Download query PDBs (Ex. wget https://www.rcsb.org/structure/1I8L). Place in 'structures' and edit the PDBs to include only one domain of interest. Ensure query names in 'queries.txt' are the same as the names in the 'structures' directory except the PDBs in 'structures' must ends with ".pdb" (Ex. A6NFU0.A.pdb). Sample PDBs are provided in 'structures'.

RUN
3) python3 getInterDCT.py
4) python3 refineInterDCT.py (ignore RuntimeWarning)

OUTPUT
Final Interfaces and location of best docked complexes are located in 'FINAL.txt'

REFERENCE
Optimal selection of suitable templates in protein interface prediction 
DOI: 10.1093/bioinformatics/btad510 

AUTHORS
Steven Grudman  steven.grudman@einsteinmed.edu  smgrudman@gmail.com
Eduardo Fajardo jfajardo@einsteinmed.edu        eduardo@fiserlab.org
Andras Fiser    andras.fiser@einsteinmed.edu

