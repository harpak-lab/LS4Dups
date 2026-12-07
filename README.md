# LS4Dups

This is the codebase for our preprint: https://www.biorxiv.org/content/10.64898/2026.10.23.761411v1



## Setup

Run "bash Setup.sh" in your terminal to create your python virtual environment and download the needed packages!

If you need to get back into your virtual environment after this, run "source venv/bin/activate."

## Organization

### FigureGen_***.py files

Files which generate the plots used in figures 3 (approx), 5 (parameters), and 6 (HoDs) in the text.

### Inference

Files instantiating the TreePlus and LS4Dups models, along with data processing and parameter inference.

### Output

Files related to generating plots or outputting data files.

### DupArg

Files related to the graph implementation of the TreePlus model (used for the Figure 3 generation).

### Simulation

Files related to running simulations using SLiM (used for the Figure 5 and 6 generation).