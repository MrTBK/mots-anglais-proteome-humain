from os.path import exists
from tkinter import *
w=[]
seqs={}
c={}
cc={}
mc=[]
mw=""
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
        r[ww]=ehseb[i]
    return r
def find_most_frequent_word(wc):
    if len(wc)==0:
        return "",0
    ahsenw=""
    ahsens=-1
    for ww,c in wc.items():
        if c>ahsens:
            ahsenw=ww
            ahsens=c
    return ahsenw,ahsens
def afficher(txt,seq="",mot=""):
    res.config(state="normal")
    res.delete("1.0",END)
    res.insert(END,txt)
    if seq!="":
        res.insert(END,"\n"+seq)
        if mot!="":
            ligne=txt.count("\n")+2
            pos=0
            while True:
                i=seq.find(mot,pos)
                if i==-1:
                    break
                res.tag_add("mot",f"{ligne}.{i}",f"{ligne}.{i+len(mot)}")
                pos=i+len(mot)
    res.config(state="disabled")
    main.update()
def maj_statut():
    status_lbl.config(text=f"{len(w)} mots | {len(seqs)} sequences")
def charger_mots():
    global w
    if not exists("english-common-words.txt"):
        afficher("Fichier introuvable : english-common-words.txt")
        return
    w=read_words("english-common-words.txt")
    maj_statut()
    afficher(f"{len(w)} mots selectionnes")
def charger_proteines():
    global seqs
    if not exists("human-proteome.fasta"):
        afficher("Fichier introuvable : human-proteome.fasta")
        return
    status_lbl.config(text="Chargement des proteines...")
    afficher("Chargement des proteines...")
    seqs=read_sequences("human-proteome.fasta")
    maj_statut()
    o=seqs.get("O95139","Introuvable")
    afficher(f"{len(seqs)} sequences lues\n\nSequence O95139 :\n{o}")
def chercher_mot(event=None):
    global mw
    mot=e_mot.get().strip().upper()
    if mot=="" or len(seqs)==0:
        afficher("Charge les proteines et ecris un mot d'abord.")
        return
    mw=mot
    ids=[pid for pid,s in seqs.items() if mot in s]
    no=sum(s.count(mot) for s in seqs.values())
    pct=(len(ids)/len(seqs))*100
    lignes=[f"{mot} found in {len(ids)} sequences ({pct:.2f}%)",f"{mot} found {no} times"]
    if ids:
        lignes.append("\nPremieres proteines : "+", ".join(ids[:20]))
    afficher("\n".join(lignes))
def analyse_sequences():
    global c
    if len(w)==0 or len(seqs)==0:
        afficher("Charge les mots et les proteines d'abord.")
        return
    status_lbl.config(text="Analyse en cours...")
    afficher("Recherche en cours...")
    c=search_words_in_proteome(w,seqs,False)
    ms,ns=find_most_frequent_word(c)
    pct=(ns/len(seqs))*100
    trouves=sorted([(v,m) for m,v in c.items() if v>0],reverse=True)
    lignes=[f"=> {ms} found in {ns} sequences ({pct:.2f}%)\n",f"{len(trouves)} mots trouves :"]
    for rg,(val,mot) in enumerate(trouves,1):
        lignes.append(f"{rg:>3}. {mot:<12} : {val} seq")
    maj_statut()
    afficher("\n".join(lignes))
def analyse_occurrences():
    global cc
    if len(w)==0 or len(seqs)==0:
        afficher("Charge les mots et les proteines d'abord.")
        return
    status_lbl.config(text="Comptage en cours...")
    afficher("Comptage en cours...")
    cc=search_words_in_proteome(w,seqs,True)
    mo,no=find_most_frequent_word(cc)
    trouves=sorted([(v,m) for m,v in cc.items() if v>0],reverse=True)
    lignes=[f"=> {mo} found {no} times\n",f"{len(trouves)} mots trouves :"]
    for rg,(val,mot) in enumerate(trouves,1):
        lignes.append(f"{rg:>3}. {mot:<12} : {val} occ")
    maj_statut()
    afficher("\n".join(lignes))
def afficher_proteine(event=None):
    if len(seqs)==0:
        afficher("Charge les proteines d'abord.")
        return
    pid=e_pid.get().strip()
    if pid not in seqs:
        afficher("Proteine introuvable : "+pid)
        return
    seq=seqs[pid]
    nb=seq.count(mw) if mw!="" else 0
    entete=f"Proteine : {pid} ({len(seq)} acides amines)\nMot : {mw or '-'} ({nb} occurrences)\n"
    afficher(entete,seq,mw)
def btn(parent,text,cmd,primary=False):
    bg="#0F766E" if primary else "#E6EFEA"
    fg="#FFFFFF" if primary else "#132A24"
    active="#115E59" if primary else "#CFE2D8"
    return Button(
        parent,text=text,command=cmd,bg=bg,fg=fg,
        activebackground=active,activeforeground=fg,
        font=("Arial",9,"bold"),bd=0,padx=10,pady=6,cursor="hand2"
    )
main=Tk()
main.title("Mots anglais dans le proteome humain")
main.geometry("980x600")
main.config(bg="#F3F4F0")
hdr=Frame(main,bg="#132A24",padx=16,pady=12)
hdr.pack(fill="x")
Label(hdr,text="Mots anglais dans le proteome humain",bg="#132A24",fg="#F8FAF9",font=("Arial",13,"bold")).pack(side="left")
status_lbl=Label(hdr,text="0 mots | 0 sequences",bg="#132A24",fg="#B8D0C8",font=("Arial",9))
status_lbl.pack(side="right")
body=Frame(main,bg="#F3F4F0",padx=14,pady=14)
body.pack(fill="both",expand=True)
sidebar=Frame(body,bg="#FFFFFF",padx=14,pady=14,highlightbackground="#D5DCD7",highlightthickness=1)
sidebar.pack(side="left",fill="y",padx=(0,12))
Label(sidebar,text="Fichiers",bg="#FFFFFF",fg="#132A24",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,4))
btn(sidebar,"Charger les mots",charger_mots).pack(fill="x",pady=3)
btn(sidebar,"Charger les proteines",charger_proteines).pack(fill="x",pady=(3,12))
Label(sidebar,text="Analyse du proteome",bg="#FFFFFF",fg="#132A24",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,4))
btn(sidebar,"Mot le plus frequent (sequences)",analyse_sequences,True).pack(fill="x",pady=3)
btn(sidebar,"Mot le plus frequent (occurrences)",analyse_occurrences,True).pack(fill="x",pady=(3,12))
Label(sidebar,text="Mot a chercher",bg="#FFFFFF",fg="#132A24",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,4))
e_mot=Entry(sidebar,font=("Arial",10),bg="#F8FAF9",fg="#18221E",relief="solid",bd=1)
e_mot.pack(fill="x",pady=(0,4))
e_mot.bind("<Return>",chercher_mot)
btn(sidebar,"Chercher mot",chercher_mot).pack(fill="x",pady=(0,12))
Label(sidebar,text="ID proteine",bg="#FFFFFF",fg="#132A24",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,4))
e_pid=Entry(sidebar,font=("Arial",10),bg="#F8FAF9",fg="#18221E",relief="solid",bd=1)
e_pid.insert(0,"O95139")
e_pid.pack(fill="x",pady=(0,4))
e_pid.bind("<Return>",afficher_proteine)
btn(sidebar,"Afficher sequence",afficher_proteine).pack(fill="x")
out_box=Frame(body,bg="#FFFFFF",padx=12,pady=12,highlightbackground="#D5DCD7",highlightthickness=1)
out_box.pack(side="right",fill="both",expand=True)
Label(out_box,text="Resultats et sequence",bg="#FFFFFF",fg="#132A24",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,6))
tx_frame=Frame(out_box,bg="#FFFFFF")
tx_frame.pack(fill="both",expand=True)
sc=Scrollbar(tx_frame)
sc.pack(side="right",fill="y")
res=Text(tx_frame,wrap="char",yscrollcommand=sc.set,bg="#FAFAF8",fg="#18221E",font=("Courier",10),bd=0,padx=10,pady=10,selectbackground="#CCE3DC",state="disabled")
res.tag_config("mot",background="#FEF08A",foreground="#713F12")
res.pack(side="left",fill="both",expand=True)
sc.config(command=res.yview)
main.mainloop()
