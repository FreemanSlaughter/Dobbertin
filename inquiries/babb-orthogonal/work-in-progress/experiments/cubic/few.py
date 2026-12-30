from scan import *
b=26
end=124
v=tracepick(False,length=end)
w=tracepick(True,length=end)
good=sum(1<<i for i in range(end-b+1) if (i+b)%3)
words={}
for s in combinations(range(1,13),3):
    if sum(s)>=16:continue
    z=(v(s)^w(s))&good
    assert z>>24==z% (1<<(end-b+1-24))
    if z and z not in words:words[z]=s
for i in range(1,5):
    ok=[]
    for group in combinations(words,i):
        a=0
        for z in group:a|=z
        if a==good:ok.append((max(max(words[z]) for z in group),sum(sum(words[z]) for z in group),group))
    if ok:
        print(len(ok))
        for m,k,group in sorted(ok)[:4]:
            print(m,k)
            for z in group:print(words[z],sorted((t+b)%24 for t in range(24) if z>>t&1))
        break
