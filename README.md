# LS4Dups

Run "bash Setup.sh" in your terminal to create your python virtual environment and download the needed packages!

If you need to get back into your virtual environment after this, run "source venv/bin/activate"

Parameter inference accepts an input file in MS format (as in the SLiM function outputMSSample()).
[MS format specifies number of segregating sites in the first line, then the positions of all such sites in the second line,
then lists each haplotype as a binary string with 1/0 as the haplotype at each site.
Here is an example with 6 segregating sites and 3 haplotypes:
"
segsites: 6
positions: 1234 5417 11234 13453 21387 25693
100100
010010
001001
"
]
Add this file to your directory in some location "./path/to/file.txt".

Suppose you want to infer the IGC rate for a pair of segmental duplicates running from
positions 0 to 10000 and 23456 to 33456 (the position numbering may be shifted as long
as the relative spacing is correct, and the numbering is consisetnt with the positions in the
MS file.)
Then in the virtual environment, run 

python3 InferIgcRate.py --file ./path/to/file.txt --bounds 0 10000 23456 33456  

You MUST specify:
- a file argument to run the program "--file". The path to the file relative to the working directory.
- the positional bounds of the duplicates "--bounds", in the order start1 end1 start2 end2

You may optionally specify
- an effective population size with "--popSize", which
will be used to rescale the estimate of igc rate at the end of the program
(otherwise estimates will be scaled by an unknown population)
- a known crossover rate with "--crossover", which will
be used to reduce the dimension of the parameter search space by 1. The code
infers igc rates better when not also jointly inferring crossover rates,
so it is strongly recommended that this parameter be specified.
- a sample size with "--sampleSize". Default is 15. The program will take a uniform subsample
of this size and use it for inference. As of now program will run very slow on sizes greater than 15.
- a scale with "--scale". Default is 1. This is for if the units you've specified your positions in, in both
the MS file and the bounds argument, are not base pairs. For example, "--scale 1000000" would be if you've
specified positions in units of MB. This is useful if your data is scaled such that the length of the sequence
is 1.