
def PairsToDBN(newpairs, length = 0, returnlevels = False, levellimit = -1):
    """Convert a list of base pairs into a dbn string of the given length"""

    # Initialize the dbn string
    dbn = ['.']*length

    # Define "brackets" for 30 pseudoknot levels (and 19 more encoded with cyrillic letters)
    # Higher levels will be simply ignored
    levels = ['()','[]','{}','<>','Aa','Bb','Cc','Dd','Ee','Ff','Gg',
              'Hh','Ii','Jj','Kk','Ll','Mm','Nn','Oo','Pp','Qq','Rr',
              'Ss','Tt','Uu','Vv','Ww','Xx','Yy','Zz',
              'Бб','Гг','Дд','Ёё','Жж','Йй','Лл','Пп',
              'Фф','Цц','Чч','Шш','Щщ','Ьь','Ыы','Ъъ','Ээ','Юю','Яя']

    # groups of non-conflicting base pairs
    groups = [[],]

    # normalize the pairs (i.e. ensure v < w)
    pairs = set((min(v, w), max(v, w)) for v, w in newpairs)
    
    for pair in sorted(pairs):

        level = 0

        # find the minimum level where the pair is not in conflict
        # with any base pair of that level
        while any(v[0]<=pair[0]<=v[1]<=pair[1] or
                  pair[0]<=v[0]<=pair[1]<=v[1] for v in groups[level]):
            level += 1
            if level == len(groups):
                groups.append([])
            if level == len(levels):
                levels.append('..')

        # add the pair to the determined level
        groups[level].append(pair)

    # kind of a bubble sort of the base pairs among the levels
    # to maximize the number of base pairs of the lowest levels
    # e.g. to turn (..[[[...)...]]] into [..(((...]...)))
    for times in range(len(groups)-1):
        for i in range(len(groups)-1):

            # take the base pairs of the current level that are in conflict with
            # the next level
            conflicting = [v for v in groups[i] if any(v[0]<=w[0]<=v[1]<=w[1] or
                                                       w[0]<=v[0]<=w[1]<=v[1]
                                                       for w in groups[i+1])]
            # if the next level group is smaller than 
            # the conflicting group -> we switch them 
            if len(conflicting) < len(groups[i+1]):
                groups[i]   = [p for p in groups[i]
                               if p not in conflicting] + groups[i+1]
                groups[i+1] = conflicting

    if returnlevels:
        levels = {}
        for lev, group in enumerate(groups):
            for bp in group:
                levels[bp] = lev + 1
        return levels

    # remove all levels higher than levellimit (if specified)
    if levellimit >= 0:
        groups = groups[:levellimit]

    # add all the pairs to the dbn string
    # according to their levels  
    for i, group in enumerate(groups):
        for pair in group:
            dbn[pair[0]] = levels[i][0]
            dbn[pair[1]] = levels[i][1]
            
    return ''.join(dbn)

def DBNToPairs(dbn):
    """Convert the dbn string into a sorted list of base pairs"""
    pairs = set()

    # keys == closing brackets, values == matching opening brackets
    closing = {'>':'<',']':'[',')':'(','}':'{','a':'A','b':'B','c':'C','d':'D',
               'e':'E','f':'F','g':'G','h':'H','i':'I','j':'J','k':'K','l':'L',
               'm':'M','n':'N','o':'O','p':'P','q':'Q','r':'R','s':'S','t':'T',
               'u':'U','v':'V','w':'W','x':'X','y':'Y','z':'Z',
               'б':'Б','г':'Г','д':'Д','ё':'Ё','ж':'Ж','й':'Й','л':'Л','п':'П',
               'ф':'Ф','ц':'Ц','ч':'Ч','ш':'Ш','щ':'Щ','ь':'Ь','ы':'Ы','ъ':'Ъ',
               'э':'Э','ю':'Ю','я':'Я',}
    # 30+19 bp stacks for 30+19 allowed pseudoknot levels
    stack = {'<':[],'(':[],'{':[],'[':[],'A':[],'B':[],'C':[],'D':[],'E':[],
             'F':[],'G':[],'H':[],'I':[],'J':[],'K':[],'L':[],'M':[],'N':[],
             'O':[],'P':[],'Q':[],'R':[],'S':[],'T':[],'U':[],'V':[],'W':[],
             'X':[],'Y':[],'Z':[],
             'Б':[],'Г':[],'Д':[],'Ё':[],'Ж':[],'Й':[],'Л':[],'П':[],'Ф':[],
             'Ц':[],'Ч':[],'Ш':[],'Щ':[],'Ь':[],'Ы':[],'Ъ':[],'Э':[],'Ю':[],
             'Я':[],}
              
    for i,v in enumerate(dbn):
        # if we observe an opening bracket
        # then add its index into the matching stack
        if v in stack: 
            stack[v].append(i)
        # else if we observe the closing bracket
        # take the opening index from the matching stack
        # and add the base pair to the pairs set
        elif v in closing:
            # this is to handle closing brackets with no
            # opening partner - they will be ignored
            if stack[closing[v]]:
                pairs.add((stack[closing[v]].pop(), i))

    return sorted(pairs)

from utils import BPMatrix, AnnotateStems
from collections import Counter


def PairsToStems(sorted_pairs, seq):

    sp = sorted_pairs

    if len(sp) < 2:
        if not sp:
            return []
        else:
            return [[[sp[0],], 1],]

    stems = [[[sp[0],], 1],]

    for i in range(1, len(sp)):

        if seq[sp[i-1][0]].islower() or\
           seq[sp[i][1]].islower() or\
           not (sp[i-1][0] + 1 == sp[i][0] and sp[i-1][1] == sp[i][1] + 1):
            stems.append([[], 0])
        stems[-1][0].append(sp[i])
        stems[-1][1] = len(stems[-1][0])

    return stems

if __name__ == "__main__":

    bpw = {'GC':3,'AU':2,'GU':1}

    cnt = {}

    masks = []
    
    with open("SRtesttrain.fas") as inp:
        lines = inp.readlines()
        for i in range(0,len(lines),3):

            name,seq,dbn = lines[i].strip(), lines[i+1].strip(), lines[i+2].strip()
            seq = seq.upper()

            pairs = DBNToPairs(dbn)
            pairs = [(v, w) for v, w in DBNToPairs(dbn) if w - v > 3]
            stems = PairsToStems(pairs,seq)

            seenstems = set()
            pairset = set(pairs)
            N = len(seq)

            for stem in stems:

                if stem[1] < 1:
                    continue

                mask = ['1' for bp in stem[0]]

                pool = set(stem[0])

                v,w = stem[0][0]

                while True:
                    v -= 1
                    w += 1
                    if v < 0 or w >= N:
                        break

                    if seq[v]+seq[w] in {'GC','CG','AU','UA','GU','UG'}:
                        pool.add((v,w))
                        if (v,w) in pairset:
                            mask = ['1',] + mask
                        else:
                            mask = ['0',] + mask
                        
                    else:
                        break

                v,w = stem[0][-1]

                while True:
                    v += 1
                    w -= 1
                    if not v+3 < w:
                        break

                    if seq[v]+seq[w] in {'GC','CG','AU','UA','GU','UG'}:
                        pool.add((v,w))
                        if (v,w) in pairset:
                            mask = mask + ['1',]
                        else:
                            mask = mask + ['0',]
                    else:
                        break

                pool = frozenset(pool)

                if pool not in seenstems:
                    seenstems.add(pool)
                    masks.append(''.join(mask))


    a = Counter(masks)
    for x in sorted(a.keys(),key = len):
        print(x,a[x])
    print(sum(a.values()))

    ''' 
    for l in range(2,11):

        totl     = sum(cnt[k] for k in cnt if len(k) == l and '1' in k)
        full     = sum(cnt[k] for k in cnt if len(k) == l and '1'*l == k)
        butedges = sum(cnt[k] for k in cnt if len(k) == l and '1'*l != k and '1' in k and '1'*(l-2)==k[1:-1])

        print(l, totl, round(full/totl,2), round(butedges/totl,2), round((totl-full-butedges)/totl,2)) 
        
        #for k in sorted(k for k in cnt if len(k)==l and '1' in k):
        #    print(k,cnt[k],round(cnt[k]/totl,2),sep='\t')



    totl     = sum(cnt[k] for k in cnt if '1' in k)
    full     = sum(cnt[k] for k in cnt if '1'*len(k) == k)
    butedges = sum(cnt[k] for k in cnt if '1'*len(k) != k and '1' in k and '1'*(len(k)-2)==k[1:-1])

    print(totl,round(full/totl,2), round(butedges/totl,2), round((totl-full-butedges)/totl,2)) '''












                       
