import time, common
if __name__ == "__main__":
    for h in (None, 2):
        t=time.time(); ws=common.build_words(h); adj,balls,bw=common.build_conflict_graph(ws)
        d=[a.bit_count() for a in adj]; bs=[len(b) for b in balls]
        print(h,len(ws),"deg",min(d),sum(d)/len(d),max(d),"ball",min(bs),sum(bs)/len(bs),max(bs),"windows",len(bw),round(time.time()-t,2))
        t=time.time()
        for g in [(1,0,2,3),(1,2,3,0)]:
            print(g, common.is_automorphism(adj, common.vertex_perm(ws,g)))
        print(common.is_automorphism(adj,[ws.index(w[::-1]) for w in ws]),"reversal", round(time.time()-t,2))
