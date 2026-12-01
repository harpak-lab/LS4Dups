python -m venv ./venv

source ./venv/bin/activate

pip install numpy scipy sympy matplotlib msprime

echo -n -e "LOCAL = \"$PWD\"\nPROCESSORS = 15\nLOCAL_SLIM = \"/usr/local/bin/slim\"" > LocalDirectory.py