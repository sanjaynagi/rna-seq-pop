#! /usr/bin/env python
###############################################################################
# parses pileup base string and returns the counts for all possible alleles 
# for each position
# reads input (mpileup output) from sys.stdin
###############################################################################

import os
import sys

class parseString(object):
    
    def __init__(self, ref, string):
        self.ref = ref.upper()
        self.string = string.upper()
        self.types = {'A':0,'G':0,'C':0,'T':0,'-':[],'*':0,'+':[],'X':[]}
        self.process()
        
    def process(self):
        # remove end of read character and iterate with an index pointer in O(D) time
        s = self.string.replace('$', '')
        n = len(s)
        ref = self.ref
        types = self.types
        ref_count = 0
        star_count = 0
        ins_list = types['+']
        del_list = types['-']
        x_list = types['X']

        i = 0
        while i < n:
            ch = s[i]
            if ch == '^':
                # skip read start mark and mapping quality character
                i += 2
            elif ch == '*':
                star_count += 1
                i += 1
            elif ch == '.' or ch == ',':
                if i + 1 == n or (s[i + 1] != '+' and s[i + 1] != '-'):
                    ref_count += 1
                    i += 1
                elif s[i + 1] == '+':
                    j = i + 2
                    while j < n and s[j].isdigit():
                        j += 1
                    indel_len = int(s[i + 2:j])
                    ins_list.append(s[j:j + indel_len])
                    i = j + indel_len
                else:
                    j = i + 2
                    while j < n and s[j].isdigit():
                        j += 1
                    indel_len = int(s[i + 2:j])
                    del_list.append(s[j:j + indel_len])
                    i = j + indel_len
            elif ch in ('A', 'C', 'G', 'T') and (i + 1 == n or (s[i + 1] != '-' and s[i + 1] != '+')):
                types[ch] += 1
                i += 1
            else:
                # unrecognized character or substitution followed by indel
                x_list.append(ch)
                i += 1

        types[ref] += ref_count
        types['*'] = star_count
        return
    def __repr__(self):
        types = self.types
        return '\t'.join(list(map(str,[types['A'], types['C'], types['G'],types['T'],\
                                  types['*']])) +\
                         list(map(','.join, [types['-'],types['+'],types['X']])))
        

def main():
    print("chrom\tpos\tref\tcov\tA\tC\tG\tT\t*\t-\t+\tX", file=sys.stdout)
    for line in sys.stdin:
        toks = line.strip('\n').split('\t')
        ref = toks[2].upper()
        cov = toks[3]
        print('\t'.join([toks[0], toks[1],ref, cov]) + '\t' + \
            parseString(ref, toks[4]).__repr__(), file=sys.stdout)

if __name__ == '__main__':
    main()
