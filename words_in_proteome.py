def read_words(filee):
    w=[]
    with open(filee,"r") as f:
        for ll in f:
            ww=ll.strip().upper()
            if len(ww)>=3:
                w.append(ww)
    return w
def read_sequences(filee):
    seq={}
    cid=""
    mr=[]
    with open(filee,"r") as f:
        for ll in f:
            ll=ll.strip()
            if ll=="":
                continue
            if ll.startswith(">"):
                if cid!="":
                    seq[cid]="".join(mr)
                p=ll[1:].split("|")
                if len(p)>1:
                    cid=p[1]
                else:
                    cid=p[0].split()[0]
                mr=[]
            else:
                mr.append(ll)
    if cid!="":
        seq[cid]="".join(mr)
    return seq
def aho_corasick(uw):
    ahi=[[{},0,[]]]
    for i,ww in enumerate(uw):
        if ww=="":
            continue
        cur=0
        for ch in ww:
            weld=ahi[cur][0]
            nxt=weld.get(ch)
            if nxt is None:
                nxt=len(ahi)
                weld[ch]=nxt
                ahi.append([{},0,[]])
            cur=nxt
        ahi[cur][2].append((i,len(ww)))
    wehed=[]
    for nxt in ahi[0][0].values():
        ahi[nxt][1]=0
        wehed.append(nxt)
    ras=0
    while ras<len(wehed):
        r=wehed[ras]
        ras+=1
        for ch,u in ahi[r][0].items():
            wehed.append(u)
            f=ahi[r][1]
            while f!=0 and ch not in ahi[f][0]:
                f=ahi[f][1]
            dha3=ahi[f][0].get(ch,0)
            ahi[u][1]=dha3
            if ahi[dha3][2]:
                ahi[u][2].extend(ahi[dha3][2])
    return ahi
def search_words_in_proteome(w,seq,co=False):
    uw=list(dict.fromkeys(w))
    r={ww:0 for ww in uw}
    if len(uw)==0 or len(seq)==0:
        return r
    ahi=aho_corasick(uw)
    ehseb=[0]*len(uw)
    ekhers=[-1]*len(uw)
    ekherp=[0]*len(uw)
    for sid,seq in enumerate(seq.values()):
        s=0
        for pos,ch in enumerate(seq):
            while s!=0 and ch not in ahi[s][0]:
                s=ahi[s][1]
            s=ahi[s][0].get(ch,0)
            out=ahi[s][2]
            if out:
                e=pos+1
                for wid,wl in out:
                    if co:
                        if ekhers[wid]!=sid or e-wl>=ekherp[wid]:
                            ehseb[wid]+=1
                            ekhers[wid]=sid
                            ekherp[wid]=e
                    elif ekhers[wid]!=sid:
                        ekhers[wid]=sid
                        ehseb[wid]+=1
    for i,ww in enumerate(uw):
        c=ehseb[i]
        r[ww]=c
        if c>0:
            if co:
                print(ww,"found",c,"times")
            else:
                print(ww,"found in",c,"seq")
    return r
def find_most_frequent_word(wc,u="seq"):
    if len(wc)==0:
        return "",0
    ahsenw=""
    ahsens=-1
    for ww,c in wc.items():
        if c>ahsens:
            ahsenw=ww
            ahsens=c
    print(ahsenw,"found ",ahsens,u)
    return ahsenw,ahsens
w=read_words("english-common-words.txt")
print("nombre de mot selectionne:",len(w))
seq=read_sequences("human-proteome.fasta")
print("nombre de seq lues :",len(seq))
print("sequence O95139 :",seq.get("O95139","Introuvable"))
print("recherche par nombre de seq")
c=search_words_in_proteome(w,seq,False)
mm,nm=find_most_frequent_word(c)
if len(seq)>0:
    p=(nm/len(seq))*100
    print("pourcentage du proteome contenant "+mm+" : {0:.2f}%".format(p))
print()
print("recherche par nombre d'occurrences:")
cc=search_words_in_proteome(w,seq,True)
mo,no=find_most_frequent_word(cc,"time")