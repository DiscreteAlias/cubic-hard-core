"""Compare the modified scan with true histories for all reachable states."""
if not __debug__:
    raise ArithmeticError("enable assertions")

# Symbols 0 = nonfull, 1 = full outside the broad interval, 2 = full
# in the broad interval only, 3 = full in both.  Use an unmodified history
# with capped run length n and good-second-vertex flag w, age t.  Start at
# an arbitrary nonfull predecessor, so a first I may need that predecessor.
seen = set()
queue = [(0,False,t,'I',0,0,False) for t in range(501)]
changes = [0,0,0]
moves = 0
while queue:
    state=queue.pop()
    if state in seen:
        continue
    seen.add(state)
    n,w,t,mode,c,j,before=state
    if mode=='I':
        assert c==min(n,2)
    if mode=='G':
        assert c==min(n,1)
        assert j==500 if before else j==t
    if mode=='B':
        assert c==min(n,2)
        assert j==(7-n if w and 2<=n<=6 and not before else 0)
    for s in range(4):
        moves+=1
        mark=s==3 and n>=1
        occ_I=s==0 and n==1
        occ_G=mark and 8<=t+1<=500
        occ_B=s==0 and w and 2<=n<=6
        nxt=(min(n+1,7) if s else 0,
             (s>=2 if n==1 else w) if s else False,
             0 if mark else min(500,t+1))
        if mode=='I':
            if not s and c==1:
                assert occ_I
                changes[0]+=1
                rec=('G',0,500,True)
            else:
                rec=('I',min(c+1,2) if s else 0,0,False)
        elif mode=='G':
            chosen=bool(c and s==3)
            if chosen and 8<=j+1<=500:
                assert occ_G and not before
                changes[1]+=1
                rec=('B',2,0,True)
            else:
                rec=('G',int(s>0),0 if chosen else min(500,j+1),
                     before and not chosen)
        else:
            # In mode B the integer j is residual exponent in F=b^(-j*theta).
            if not s and j:
                assert occ_B and not before
                changes[2]+=1
                rec=('I',0,0,False)
            elif not s:
                rec=('B',0,0,False)
            else:
                rec=('B',min(c+1,2),5 if c==1 and s>=2 else max(0,j-1),before)
        queue.append(nxt+rec)
assert min(changes)>0
print(len(seen),"reachable records,",moves,"transitions, I G B switches",*changes)
