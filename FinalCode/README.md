MutaMine

MutaMine reads research papers about enzymes and finds the mutations in them (like E280S). For each mutation it finds the protein, says if the change made things better or worse, links it to a GO term, and shows it on a 3D model.

CS BIOL 3553, Fall 2026. Jonah Lutchmedial and Jeremy Qiao.

What you need
Python 3
The requests package: pip3 install requests
An internet connection (the program talks to NCBI, PubTator3, UniProt and AlphaFold)
Run it on our 38 papers
python3 run_pipeline.py

This runs every step and writes:

mutamine_results.csv: one row per mutation, with the protein, better or worse, GO term and sentence
final_scores.csv: the scores for every step
structures/icn3d_links.txt and structures/protvar_links.txt: links to see each mutation in 3D

To use the protein list from the data set instead of finding it from the abstract:

python3 run_pipeline.py --proteins corpus
Run it on any paper
python3 mutamine.py 21468194

Give it one or more PubMed IDs. It downloads the paper (or only the abstract if the full text is not free), runs every step, and puts the results in runs/<PMID>/.

Files
File	What it does
fetch_papers.py	Downloads the text of each paper
extract_mutations_mf.py	Finds mutations with MutationFinder
extract_mutations.py	Our first regex version (other scripts still use some of its parts)
find_proteins.py	Finds the protein names in the abstract and searches UniProt
ground_mutations.py	Checks the mutation letters against the protein sequence
impact_direction.py	Decides better or worse from the sentence
fetch_go.py	Downloads each protein's GO list from UniProt
link_go.py	Picks a GO term for each mutation
map_structures.py	Makes the 3D views (iCn3D, 3Dmol) and ProtVar links
evaluate.py	Scores every step against the answer list
run_pipeline.py	Runs all steps on the 38 papers
mutamine.py	Runs all steps on any PubMed ID
check_coverage.py	Checks how many papers have text
enzyminer-corpus-demo.csv	The data set with the answer list
go_mf.tsv	The GO terms we use
papers/	The text of the 38 papers
mutationfinder/	MutationFinder 1.1, moved to Python 3
viewer/	3Dmol.js for the offline 3D page
Credits

MutationFinder (Caporaso et al., 2007), PubTator3, UniProt, AlphaFold, iCn3D, 3Dmol.js, ProtVar and the EnzyMiner data set.
