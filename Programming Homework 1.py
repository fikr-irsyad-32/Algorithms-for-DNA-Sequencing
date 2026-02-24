# 1. 
!curl -k -O https://d28rh4a8wq0iu5.cloudfront.net/ads1/data/lambda_virus.fa

def readGenome(filename):
    genome = ''
    with open(filename, 'r') as f:
        for line in f:
            # ignore header line with genome information
            if not line[0] == '>':
                genome += line.rstrip()
    return genome

lambda_genome = readGenome('lambda_virus.fa')

def naive(p, t):
    occurrences = []
    for i in range(len(t) - len(p) + 1):
        match = True
        for j in range(len(p)):
            if t[i+j] != p[j]:
                match = False
                break
        if match:
          occurrences.append(i)
    return occurrences

def reverseComplement(s):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    t = ''
    for base in s:
        t = complement[base] + t
    return t

lambda_reads = 'TTCAAGCC'

matches = naive(lambda_reads, lambda_genome)
if lambda_reads != reverseComplement(lambda_reads): 
    matches.extend(naive(reverseComplement(lambda_reads), lambda_genome))
print ('Jumlah kemunculan adalah : %d' % len(matches))
print ('kemunculan pertama adalah : %d' % min(matches))

# 2. 
def naive_2mm(p, t, mm_tol):
    occurrences = []
    for i in range(len(t) - len(p) + 1):
        missmatch = 0
        for j in range(len(p)): 
            if t[i+j] != p[j]:
                missmatch += 1
            if missmatch > mm_tol:
                break
        if missmatch <= mm_tol:
          occurrences.append(i)
    return occurrences

lambda_reads = 'AGGAGGTT'

matches = naive_2mm(lambda_reads, lambda_genome, 2) 

print ('Jumlah kemunculan adalah : %d' % len(matches))
print ('kemunculan pertama adalah : %d' % min(matches))

# 3.
!curl -k -O https://d28rh4a8wq0iu5.cloudfront.net/ads1/data/ERR037900_1.first1000.fastq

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

human_reads, _ = readFastq('ERR037900_1.first1000.fastq')

def findNByPos(reads):
    ''' Find the N ratio at each position in the read '''
    # Keep track of the number of N bases and the total number of bases at each position
    N = [0] * 1000 #semua panjang sekuen adalah 1000
    totals = [0] * 1000
    for read in reads:
        for i in range(len(read)):
            if read[i] == 'N':
                N[i] += 1
            totals[i] += 1
    # Divide G/C counts by total counts to get the average at each position
    for i in range(len(N)):
        if totals[i] > 0:
            N[i] /= float(totals[i])
    return N

%matplotlib inline
import matplotlib.pyplot as plt
N = findNByPos(human_reads)
plt.plot(range(len(N)), N)
plt.show()    

posisi = []
for i in range (len (N)):
    if N[i] > 0.5:
        posisi.append(i)
print (posisi)