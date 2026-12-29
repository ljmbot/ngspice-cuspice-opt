import subprocess,sys
P=dict(RON=1e-3,A=3.0,B=2.0); vc=0.0; vd=2.0
# (kind, line, expected)
T=[('v','V={1/RON-1e-7}',1/1e-3-1e-7),
('v','V=1e-7+{1/RON-1e-7}*V(c)',1e-7),
('v','V=1e-7+(V(c)>0.5)*{1/RON-1e-7}',1e-7),
('v','V=V(d)*{A-B}',2),('v','V=V(d)-{A-B}',1),('v','V=V(d)/{A+B}',.4),('v','V=V(d)**{A-B}',2),
('v','V={A-B}*V(d)',2),('v','V={A*{B+1}}*V(d)',18),('v','V={V(d)*{A+B}}',10),('v','V={A}*V(d)+{B}',8),
('v','V=-{A-B}',-1),('v','V=V(d)>={A-B} ? {A+B}*2 : {A-B}*2',10),('v','V=V(d)=={A-1} ? 7 : 8',7),
('v','V=max({A-B},V(d))*{A-1}',4),('v','V=pwl(V(d),0,0,{A},30)',20),('v','V={A-B}*V(d) tc1={B}',2),('v',"V={ A - B } * V(d)",2),
('e','VALUE={V(d)*{A-B}+V(d)}',4),('e','VALUE={V(d)*{A}+V(d)}',8),('e','VALUE = {{A-B}*V(d)}',2),
('e','TABLE {V(d)*{A-B}+V(d)} = (0,0) (10,100)',40),('e','TABLE {V(d)*{A}+V(d)} = (0,0) (10,100)',80),
('e','VOL={V(d)*{A-B}}',2),('r','R={V(d)*{A-B}}',2),('r','R={{A+B}*V(d)}',10),
('g','VALUE={V(d)*{A-B}+V(d)}',-4),('g','TABLE {V(d)*{A-B}+V(d)} = (0,0) (10,100)',-40),
('x','',2)]
def deck():
    o=['* t','.param RON=1m A=3 B=2','Vc c 0 0','Vd d 0 2','.subckt S o d p: params: A=9 B=1'.replace(' p:',''),'B1 o 0 V=V(d)*{A-B}','.ends']
    for i,(k,l,_) in enumerate(T):
        n=f'n{i}'
        if k=='v': o.append(f'B{i} {n} 0 {l}')
        if k in'eg': o+= [f'{k}{i} {n} 0 {l}']+([f'Rg{i} {n} 0 1'] if k=='g' else [])
        if k=='r': o+=[f'I{i} 0 {n} 1',f'R{i} {n} 0 {l}']
        if k=='x': o.append(f'X{i} {n} d S A=4 B=3')
    return '\n'.join(o+['.control','op','set numdgt=12']+[f'echo N{i} $&v(n{i})' for i in range(len(T))]+['quit 0','.endc','.end',''])
open('n.cir','w').write(deck())
for b in sys.argv[1:]:
  for c in ('all','hs','ps',''):
    open('.spiceinit','w').write(f'set ngbehavior={c}\n' if c else '')
    r=subprocess.run([b]+['-b','n.cir'],capture_output=True,text=True)
    v={x.split()[0]:float(x.split()[1]) for x in r.stdout.splitlines() if x.startswith('N') and len(x.split())==2 and x[1].isdigit()}
    bad=[(T[i][0],T[i][1],T[i][2],v.get(f'N{i}')) for i in range(len(T)) if v.get(f'N{i}') is None or abs(v[f'N{i}']-T[i][2])>1e-6*max(1,abs(T[i][2]))]
    print(b.split('/')[-2:],c or '-',len(v),'values,',len(bad),'wrong')
    if len(v)<3: print(r.stdout[-300:],r.stderr[-500:])
    if c=='all' or 'build' in b:
      for x in bad if v else []: print('   ',x)
