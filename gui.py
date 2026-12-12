from os.path import exists
from tkinter import *
from tkinter import filedialog
from tkinter import messagebox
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
def afficher_texte(ht,seq="",mot=""):
    zt.config(state="normal")
    zt.delete("1.0",END)
    zt.insert(END,ht)
    if seq!="":
        zt.insert(END,"\n"+seq)
        if mot!="":
            ls=ht.count("\n")+2
            pos=0
            p1=-1
            while True:
                i=seq.find(mot,pos)
                if i==-1:
                    break
                if p1==-1:
                    p1=i
                zt.tag_add(
                    "mot_trouve",
                    str(ls)+"."+str(i),
                    str(ls)+"."+str(i+len(mot)),
                )
                pos=i+len(mot)
            if p1!=-1:
                zt.see(str(ls)+"."+str(p1))
    zt.config(state="disabled")
def ouvrir_vue(nv):
    v_res.pack_forget()
    v_exp.pack_forget()
    if nv=="resume":
        v_res.pack(fill="both",expand=True)
        b_vr.config(bg="#1D4ED8",fg="#FFFFFF")
        b_ve.config(bg="#E2E8F0",fg="#0F172A")
    else:
        v_exp.pack(fill="both",expand=True)
        b_ve.config(bg="#1D4ED8",fg="#FFFFFF")
        b_vr.config(bg="#E2E8F0",fg="#0F172A")
def choisir_fichier(ch):
    f=filedialog.askopenfilename()
    if f!="":
        ch.delete(0,END)
        ch.insert(0,f)
def charger_donnees():
    global w,seqs,c,cc,mc
    cm=e_m.get().strip()
    cf=e_f.get().strip()
    if cm=="" or cf=="":
        messagebox.showwarning("Attention","Indiquez les deux fichiers.")
        return
    if not exists(cm):
        messagebox.showerror("Erreur","Fichier introuvable : "+cm)
        return
    if not exists(cf):
        messagebox.showerror("Erreur","Fichier introuvable : "+cf)
        return
    lbl_st.config(text="Chargement...")
    main.update()
    w=read_words(cm)
    seqs=read_sequences(cf)
    c={}
    cc={}
    mc=[]
    lb_t.delete(0,END)
    l_m.config(text=str(len(w)))
    l_s.config(text=str(len(seqs)))
    l_o.config(text=seqs.get("O95139","Introuvable"))
    l_ts.config(text="-")
    l_to.config(text="-")
    lbl_st.config(text=str(len(w))+" mots | "+str(len(seqs))+" sequences")
    afficher_texte("Fichiers charges. Lancez l'analyse dans la vue Resume ou cherchez un mot ici.")
def lancer_analyse():
    global c,cc,mc
    if len(w)==0 or len(seqs)==0:
        messagebox.showwarning("Attention","Chargez d'abord les fichiers.")
        return
    b_an.config(state="disabled")
    lbl_st.config(text="Analyse du proteome en cours...")
    main.update()
    try:
        c=search_words_in_proteome(w,seqs,False)
        cc=search_words_in_proteome(w,seqs,True)
    finally:
        b_an.config(state="normal")
    ms,ns=find_most_frequent_word(c)
    mo,no=find_most_frequent_word(cc)
    pct=(ns/len(seqs))*100 if len(seqs)>0 else 0
    tr=[mot for mot,val in c.items() if val>0]
    tr.sort(key=lambda mot:(-c[mot],-cc[mot],mot))
    mc=tr
    l_ts.config(text=ms+" ("+str(ns)+" sequences, {0:.2f}%".format(pct)+")")
    l_to.config(text=mo+" ("+str(no)+" occurrences)")
    l_top.config(text="Classement des "+str(len(mc))+" mots trouves (double-clic pour explorer)")
    lbl_st.config(text=str(len(mc))+" mots trouves | "+str(len(seqs))+" sequences")
    lb_t.delete(0,END)
    for rg,mot in enumerate(mc,1):
        pw=(c[mot]/len(seqs))*100
        lg="{0:>3}. {1:<14} | {2:>5} seq ({3:>5.2f}%) | {4:>5} occ".format(
            rg,mot,c[mot],pw,cc[mot])
        lb_t.insert(END,lg)
def ouvrir_mot_depuis_classement(event=None):
    sel=lb_t.curselection()
    if len(sel)==0:
        return
    mot=mc[sel[0]]
    e_mot.delete(0,END)
    e_mot.insert(0,mot)
    ouvrir_vue("explorer")
    chercher_mot()
def chercher_mot(event=None):
    global mw
    if len(seqs)==0:
        messagebox.showwarning("Attention","Chargez d'abord les fichiers.")
        return
    mot=e_mot.get().strip().upper()
    if mot=="":
        messagebox.showwarning("Attention","Entrez un mot anglais.")
        return
    mw=mot
    ns=0
    no=0
    ids=[]
    for pid,seq in seqs.items():
        occ=seq.count(mot)
        if occ>0:
            ns+=1
            no+=occ
            ids.append(pid)
    pct=(ns/len(seqs))*100 if len(seqs)>0 else 0
    l_exp.config(
        text="Mot : "+mot+" | "+str(ns)+" / "+str(len(seqs))
        +" ({0:.2f}%".format(pct)+") | "+str(no)+" occurrences")
    lb_p.delete(0,END)
    lim=300 if len(ids)>300 else len(ids)
    for i in range(lim):
        lb_p.insert(END,ids[i])
    l_pt.config(
        text="Proteines ("+("300 sur "+str(len(ids)) if len(ids)>300 else str(len(ids)))+")")
    if len(ids)>0:
        lb_p.selection_set(0)
        afficher_proteine()
    else:
        afficher_texte("Aucune sequence ne contient le mot "+mot+".")
def afficher_proteine(event=None):
    sel=lb_p.curselection()
    if len(sel)==0:
        return
    pid=lb_p.get(sel[0])
    seq=seqs.get(pid,"")
    nb=seq.count(mw) if mw!="" else 0
    ht=(
        "Proteine : "+pid+" ("+str(len(seq))+" acides amines)\n"
        +"Occurrences de "+(mw if mw!="" else "-")+" : "+str(nb)+"\n")
    afficher_texte(ht,seq,mw)
def chercher_proteine_directe(event=None):
    if len(seqs)==0:
        messagebox.showwarning("Attention","Chargez d'abord les fichiers.")
        return
    pid=e_pid.get().strip()
    if pid=="":
        return
    if pid not in seqs:
        messagebox.showinfo("Information","Proteine introuvable : "+pid)
        return
    seq=seqs[pid]
    nb=seq.count(mw) if mw!="" else 0
    ht=(
        "Proteine : "+pid+" ("+str(len(seq))+" acides amines)\n"
        +"Mot surligne : "+(mw if mw!="" else "aucun")
        +" ("+str(nb)+" occurrence(s))\n")
    afficher_texte(ht,seq,mw)
main=Tk()
main.title("mots anglais dans le proteome humain")
main.geometry("1020x660")
main.config(bg="#F1F5F9")
hdr=Frame(main,bg="#0F172A",padx=16,pady=12)
hdr.pack(fill="x")
Label(hdr,text="mots anglais dans le proteome humain",bg="#0F172A",fg="#FFFFFF",font=("Arial",14,"bold")).pack(side="left")
lbl_st=Label(hdr,text="aucun fichier charge",bg="#0F172A",fg="#CBD5E1",font=("Arial",10))
lbl_st.pack(side="right")
bar=Frame(main,bg="#FFFFFF",padx=14,pady=8,highlightbackground="#CBD5E1",highlightthickness=1)
bar.pack(fill="x")
b_vr=Button(bar,text="Vue 1 : resume et analyse",command=lambda:ouvrir_vue("resume"),bg="#1D4ED8",fg="#FFFFFF",font=("Arial",9,"bold"),bd=0,padx=14,pady=5)
b_vr.pack(side="left",padx=(0,8))
b_ve=Button(bar,text="Vue 2 : rcherche mot et poteine",command=lambda:ouvrir_vue("explorer"),bg="#E2E8F0",fg="#0F172A",font=("Arial",9,"bold"),bd=0,padx=14,pady=5)
b_ve.pack(side="left")
box=Frame(main,bg="#F1F5F9",padx=14,pady=12)
box.pack(fill="both",expand=True)
v_res=Frame(box,bg="#F1F5F9")
f_box=Frame(v_res,bg="#FFFFFF",padx=12,pady=10,highlightbackground="#CBD5E1",highlightthickness=1)
f_box.pack(fill="x",pady=(0,10))
f_box.columnconfigure(1,weight=1)
f_box.columnconfigure(4,weight=1)
Label(f_box,text="Mots :",bg="#FFFFFF",fg="#334155",font=("Arial",9)).grid(row=0,column=0,sticky="w",padx=(0,6))
e_m=Entry(f_box,bd=1,font=("Arial",9))
e_m.insert(0,"english-common-words.txt")
e_m.grid(row=0,column=1,sticky="ew")
Button(f_box,text="...",command=lambda:choisir_fichier(e_m),bg="#E2E8F0",fg="#0F172A",bd=0,padx=8,pady=2).grid(row=0,column=2,padx=(4,12))
Label(f_box,text="FASTA :",bg="#FFFFFF",fg="#334155",font=("Arial",9)).grid(row=0,column=3,sticky="w",padx=(0,6))
e_f=Entry(f_box,bd=1,font=("Arial",9))
e_f.insert(0,"human-proteome.fasta")
e_f.grid(row=0,column=4,sticky="ew")
Button(f_box,text="...",command=lambda:choisir_fichier(e_f),bg="#E2E8F0",fg="#0F172A",bd=0,padx=8,pady=2).grid(row=0,column=5,padx=(4,12))
Button(f_box,text="Charger",command=charger_donnees,bg="#E2E8F0",fg="#0F172A",font=("Arial",9,"bold"),bd=0,padx=12,pady=4).grid(row=0,column=6,padx=(0,8))
b_an=Button(f_box,text="Lancer analyse complete",command=lancer_analyse,bg="#1D4ED8",fg="#FFFFFF",font=("Arial",9,"bold"),bd=0,padx=14,pady=4)
b_an.grid(row=0,column=7)
r_box=Frame(v_res,bg="#FFFFFF",padx=14,pady=12,highlightbackground="#CBD5E1",highlightthickness=1)
r_box.pack(fill="x",pady=(0,10))
r_box.columnconfigure(1,weight=1)
lrep=[
    ("mots selectionne ","l_m"),
    ("sequences lues ","l_s"),
    ("Verification  ","l_o"),
    ("Mot le plus frequent(sequences) :","l_ts"),
    ("Mot le plus frequent(occurrences) :","l_to"),]
reps={}
for i,(titre,cle) in enumerate(lrep):
    Label(r_box,text=titre,bg="#FFFFFF",fg="#475569",font=("Arial",9,"bold")).grid(row=i,column=0,sticky="w",pady=3,padx=(0,12))
    lbl=Label(
        r_box,
        text="-",
        bg="#FFFFFF",
        fg="#0F172A",
        font=("Courier" if cle=="l_o" else "Arial",9),
        anchor="w",
        justify="left",
        wraplength=650 if cle=="l_o" else 0,
    )
    lbl.grid(row=i,column=1,sticky="ew",pady=3)
    reps[cle]=lbl
l_m=reps["l_m"]
l_s=reps["l_s"]
l_o=reps["l_o"]
l_ts=reps["l_ts"]
l_to=reps["l_to"]
t_box=Frame(v_res,bg="#FFFFFF",padx=12,pady=10,highlightbackground="#CBD5E1",highlightthickness=1)
t_box.pack(fill="both",expand=True)
l_top=Label(t_box,text="classement des mots trouves",bg="#FFFFFF",fg="#0F172A",font=("Arial",10,"bold"))
l_top.pack(anchor="w",pady=(0,6))
lt_box=Frame(t_box,bg="#FFFFFF")
lt_box.pack(fill="both",expand=True)
sc_t=Scrollbar(lt_box)
sc_t.pack(side="right",fill="y")
lb_t=Listbox(lt_box,yscrollcommand=sc_t.set,selectbackground="#1D4ED8",selectforeground="#FFFFFF",font=("Courier",10),bd=1)
lb_t.pack(side="left",fill="both",expand=True)
lb_t.bind("<Double-Button-1>",ouvrir_mot_depuis_classement)
sc_t.config(command=lb_t.yview)
v_exp=Frame(box,bg="#F1F5F9")
v_exp.columnconfigure(1,weight=1)
v_exp.rowconfigure(0,weight=1)
cg=Frame(v_exp,bg="#FFFFFF",padx=12,pady=10,highlightbackground="#CBD5E1",highlightthickness=1)
cg.grid(row=0,column=0,sticky="ns",padx=(0,10))
Label(cg,text="mot",bg="#FFFFFF",fg="#0F172A",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,4))
rm=Frame(cg,bg="#FFFFFF")
rm.pack(fill="x",pady=(0,8))
e_mot=Entry(rm,bd=1,width=18,font=("Arial",10))
e_mot.pack(side="left",padx=(0,6))
e_mot.bind("<Return>",chercher_mot)
Button(rm,text="ahercher",command=chercher_mot,bg="#1D4ED8",fg="#FFFFFF",font=("Arial",9,"bold"),bd=0,padx=10,pady=3).pack(side="left")
l_exp=Label(cg,text="aucun mot recherche",bg="#F8FAFC",fg="#334155",font=("Arial",8,"bold"),padx=8,pady=6,anchor="w")
l_exp.pack(fill="x",pady=(0,10))
Label(cg,text="acces par id",bg="#FFFFFF",fg="#0F172A",font=("Arial",9,"bold")).pack(anchor="w",pady=(0,4))
rp=Frame(cg,bg="#FFFFFF")
rp.pack(fill="x",pady=(0,10))
e_pid=Entry(rp,bd=1,width=18,font=("Arial",9))
e_pid.insert(0,"O95139")
e_pid.pack(side="left",padx=(0,6))
e_pid.bind("<Return>",chercher_proteine_directe)
Button(rp,text="Afficher",command=chercher_proteine_directe,bg="#E2E8F0",fg="#0F172A",font=("Arial",9,"bold"),bd=0,padx=10,pady=3).pack(side="left")
l_pt=Label(cg,text="Proteines (0)",bg="#FFFFFF",fg="#334155",font=("Arial",9,"bold"))
l_pt.pack(anchor="w",pady=(0,4))
lp_box=Frame(cg,bg="#FFFFFF")
lp_box.pack(fill="both",expand=True)
sc_p=Scrollbar(lp_box)
sc_p.pack(side="right",fill="y")
lb_p=Listbox(lp_box,yscrollcommand=sc_p.set,selectbackground="#1D4ED8",selectforeground="#FFFFFF",font=("Courier",9),bd=1)
lb_p.pack(side="left",fill="both",expand=True)
lb_p.bind("<<ListboxSelect>>",afficher_proteine)
sc_p.config(command=lb_p.yview)
cd=Frame(v_exp,bg="#FFFFFF",padx=12,pady=10,highlightbackground="#CBD5E1",highlightthickness=1)
cd.grid(row=0,column=1,sticky="nsew")
Label(cd,text="Sequence",bg="#FFFFFF",fg="#0F172A",font=("Arial",10,"bold")).pack(anchor="w",pady=(0,6))
tx_box=Frame(cd,bg="#FFFFFF")
tx_box.pack(fill="both",expand=True)
sc_tx=Scrollbar(tx_box)
sc_tx.pack(side="right",fill="y")
zt=Text(tx_box,wrap="char",yscrollcommand=sc_tx.set,bg="#F8FAFC",fg="#0F172A",font=("Courier",10),bd=1,padx=10,pady=10,state="disabled")
zt.tag_config("mot_trouve",background="#FEF08A",foreground="#854D0E")
zt.pack(side="left",fill="both",expand=True)
sc_tx.config(command=zt.yview)
ouvrir_vue("resume")
if exists("english-common-words.txt") and exists("human-proteome.fasta"):
    charger_donnees()
main.mainloop()
