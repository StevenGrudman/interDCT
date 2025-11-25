import os
import importlib.util
import sys
import subprocess

# Check python packages
for package_name in ['os','operator','itertools','glob','statistics','pandas','subprocess','numpy','scipy','random']:
	spec = importlib.util.find_spec(package_name)
	if spec is None:
		print(package_name +' is not installed for python3')
		sys.exit()

### Check if numpy is installed for python2
try:
	subprocess.check_call(['python2', '-c', 'import numpy'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
except subprocess.CalledProcessError:
	print('NumPy is NOT installed for python2')
	sys.exit()

# Check paths
config = {}
file = f'./pathsAndExecutables.txt'
fh = open(file)
for f in fh:
	f = f.strip()
	f = f.split("=")
	config[f[0].strip()] = f[1].strip()
fh.close()

if os.path.exists(f'{config["modellerPath"]}/{config["modellerExecutable"]}') == False:
	print(f'Cannot find Modeller')
	sys.exit()
if os.path.exists(f'{config["clustalwPath"]}/{config["clustalwExecutable"]}') == False:
	print(f'Cannot find Clustalw')
	sys.exit()
if os.path.isdir(config["naccessPath"]) == False:
	print(f'Cannot find Naccess')
	sys.exit()
if os.path.isdir(config["zdockPath"]) == False:
	print(f'Cannot find ZDOCK')
	sys.exit()
if os.path.isdir(config["cdhitPath"]) == False:
	print(f'Cannot find cd-hit')
	sys.exit()
if os.path.isdir(config["psiblastPath"]) == False:
	print(f'Cannot find Psiblast')
	sys.exit()
if os.path.exists(config["nr90"]) == False:
	print(f'Cannot find nr90 database')
	sys.exit()
if os.path.exists(f'{config["python2Path"]}/{config["python2Exe"]}') == False:
	print(f'Cannot find python2')
	sys.exit()

homeDir = os.getcwd()

queries = []
file = f'{homeDir}/queries.txt'
fh = open(file)
for f in fh:
	queries.append(f.strip())
fh.close()

os.system('cat pdbs.txt queries.txt > pdbsAndQueries.txt')

# Extracts FASTA files from queries PDBs in 'structures' 
os.system('python3 extractFASTA.py')

# Runs naccess on all query structures
os.system('bash get_SA.PDB.sh')

#######################

### RUN SAMMI. Longest step. Takes ~3 hours per query
for q in queries:
	os.system(f'python3 conservationAnalysis_local/SAMMI.py {q}')

# #######################

# Renumbers residue numbers in
os.system('python3 renumber.py')

# Does all pairwasie structural alignments and sets up directories
os.system(f'bash setupSingleTempsAndDir.sh')

# Maps pairwise interface residues
os.system('python3 singleTemplateMappedResidues.py')

# Calculates pairwise fscores
os.system('python3 singleAlignFscores.py')

# Clusters queries with most similar templates
os.system('python3 predictTemplateClusters.py')

# Does all pairwise structural alignments for each query and its respective cluster of templates 
os.system(f'bash setupClusterAlignments.sh')

# Counts residues that were mapped from the clustered templates to the query 
os.system(f'python3 countMappedResidues.py')

# Makes confidence assessment and makes an interDCT prediction
os.system(f'python3 clusterConfidence.py')

# Cleans up directories
os.system(f'python3 cleanup.py')
