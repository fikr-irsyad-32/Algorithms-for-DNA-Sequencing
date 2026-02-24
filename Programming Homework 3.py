!curl -k -O https://d28rh4a8wq0iu5.cloudfront.net/ads1/data/chr1.GRCh38.excerpt.fasta

def readGenome(filename):
    genome = ''
    with open(filename, 'r') as f:
        for line in f:
            # ignore header line with genome information
            if not line[0] == '>':
                genome += line.rstrip()
    return genome

genome = readGenome('chr1.GRCh38.excerpt.fasta')

# 1. editDistance modified
def editDistance(x, y):
    # Create distance matrix
    D = []
    for i in range(len(x)+1):
        D.append([0]*(len(y)+1))
    # Initialize first row and column of matrix
    for i in range(len(x)+1):
        D[i][0] = i
    # Fill in the rest of the matrix
    for i in range(1, len(x)+1):
        for j in range(1, len(y)+1):
            distHor = D[i][j-1] + 1
            distVer = D[i-1][j] + 1
            if x[i-1] == y[j-1]:
                distDiag = D[i-1][j-1]
            else:
                distDiag = D[i-1][j-1] + 1
            D[i][j] = min(distHor, distVer, distDiag)
    lastrow = []
    for i in range(len(y)+1):
        n = D[-1][i]
        lastrow.append(n)
    # Edit distance is the value in the bottom right corner of the matrix
    return min(lastrow)

x = 'GATTTACCAGATTGAG'
y = genome
print (editDistance(x, y))

# 2. overlap modified
!curl -k -O https://d28rh4a8wq0iu5.cloudfront.net/ads1/data/ERR266411_1.for_asm.fastq

def readFastq(filename):
    sequences = []
    qualities = []
    with open(filename) as fh:
        while True:
            fh.readline() # skip name line
            seq = fh.readline().rstrip() # read base sequence
            fh.readline() # skip placeholder line
            qual = fh.readline().rstrip() #base quality line
            if len(seq) == 0:
                break
            sequences.append(seq)
            qualities.append(qual)
    return sequences, qualities

reads, _ = readFastq('ERR266411_1.for_asm.fastq')

def overlap(a, b, min_length=3):
    """ Return length of longest suffix of 'a' matching
        a prefix of 'b' that is at least 'min_length'
        characters long.  If no such overlap exists,
        return 0. """
    start = 0  # start all the way at the left
    while True:
        start = a.find(b[:min_length], start)  # look for b's suffx in a
        if start == -1:  # no more occurrences to right
            return 0
        # found occurrence; check for full suffix/prefix match
        if b.startswith(a[start:]):
            return len(a)-start
        start += 1  # move just past previous match

def overlap_all_pairs(reads, k):
    kmer_reads = {}
    for r in reads:
        for j in range(len(r) - k + 1):
            km = r[j:j+k]
            kmer_reads.setdefault(km, set()).add(r)
    olaps = []
    for r in reads:
        suffix = r[-k:]
        a = r
        for b in kmer_reads[suffix]:
            if b == r:   
                continue             
            olen = overlap(a, b, min_length=k)
            if olen > 0:
                olaps.append((a, b))
    return len(olaps), len(set(a for (a, b) in olaps))   

overlap_all_pairs(reads, 30)