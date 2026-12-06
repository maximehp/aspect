"""Reuse H's ordinary prologue without a second traversal in paid shaders."""
def patch(e,audit,late=False):
    p=e/'domain.metal';s=p.read_text()
    i=s.index('inline uint2 headContacts(')
    j=s.index('    return skip;',i)
    head=s[i:j].replace('headContacts(','headContacts(thread uint &lit,').replace('        sum+=','        ++lit;sum+=')
    s=s[:i]+head+s[j:]
    i=s.index('        skip=headContacts(');j=s.index('\n',i)
    call='        uint lit=0;'+s[i:j].replace('headContacts(','headContacts(lit,')
    tail='''if(lit==2&&posSmooth(a,radius)){
        PosDecision tail=posTail(scene,a,m,sum);
        ACTION
    }'''.replace('ACTION','decision=tail;' if audit else 'return tail.value;')
    if late:tail=tail.replace('posTail(','posLate(')
    s=s[:i]+call+'\n        '+tail+s[j:]
    if audit:
        s=s.replace('posOld(thread uint3 &op,','posOld(thread PosDecision &decision,thread uint3 &op,')
        s=s.replace('posOld(op,scene,','posOld(z,op,scene,')
    p.write_text(s)
