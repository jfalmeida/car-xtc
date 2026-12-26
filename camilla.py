#!/usr/bin/env python3
"""Plays everything on this Mac through CamillaDSP with the filters of an XTC_filtro.json, and switches mode while it plays.
  python3 camilla.py XTC_filtro.json          (add 44100 or 48000 at the end to force a rate)
Needs only Python 3, the camilladsp program and BlackHole 2ch. It makes a folder camilla_xtc/ with the settings.
CamillaDSP only applies filters. The RACE modes use its own built-in method, with no measurement (version 4 or later)."""
import sys, os, json, base64, struct, subprocess, signal, random, shutil, re, time, stat, math
FS=48000   # the rate of the filter file; everything runs at the rate of the chosen output
RACE={'RACE típico':(3.0,.09,.83),'RACE carro':(6.0,.40,.98)}   # attenuation dB, delay ms, level so that it plays as loud as the others

def resample(chans,fs):
    """windowed-sinc resampling of a filter from 48 kHz to fs"""
    if fs==FS: return chans
    q=FS/fs; c=min(1.,.98/q); W=32/c; n=len(chans[0]); out=[[] for _ in chans]
    for i in range(int(n/q)):
        x=i*q; a=max(0,math.ceil(x-W)); b=min(n,math.floor(x+W)+1); k=[]
        for j in range(a,b):
            t=x-j; y=math.pi*c*t; k.append(q*c*(math.sin(y)/y if y else 1.)*(.5+.5*math.cos(math.pi*t/W)))
        for o,h in zip(out,chans): o.append(sum(u*v for u,v in zip(k,h[a:b])))
    return out
def wav(path,chans,fs=FS):
    """32-bit float WAV"""
    n=len(chans); data=struct.pack(f'<{n*len(chans[0])}f',*[v for fr in zip(*chans) for v in fr])
    with open(path,'wb') as f: f.write(b'RIFF'+struct.pack('<I',36+len(data))+b'WAVEfmt '+struct.pack('<IHHIIHH',16,3,n,fs,fs*4*n,4*n,32)+b'data'+struct.pack('<I',len(data))+data)
def taps(m):
    b=base64.b64decode(m['ir']); v=struct.unpack(f'<{len(b)//4}f',b); k=len(v)//4; return [v[i*k:(i+1)*k] for i in range(4)]   # L>L L>R R>L R>R
def src(l): return ''.join(f'          - {{channel: {c}, gain: 0, inverted: false}}\n' for c in l)
def mixer(name,i,rows): return f'  {name}:\n    channels: {{in: {i}, out: {len(rows)}}}\n    mapping:\n'+''.join(f'      - dest: {d}\n        sources:\n{src(r)}' for d,r in enumerate(rows))
def biquad(name,kind,fc): return f'  {name}:\n    type: BiquadCombo\n    parameters: {{type: LinkwitzRiley{kind}, freq: {fc}, order: 4}}\n'
def matrix(m,file,gain):
    """2 in -> 4 filters -> 2 out"""
    F=''.join(f'  h{i}:\n    type: Conv\n    parameters: {{type: Wav, filename: "{file}", channel: {i}}}\n' for i in range(4))+f'  vol:\n    type: Gain\n    parameters: {{gain: {gain:.6f}, scale: linear}}\n'
    M=mixer('abre',2,[[0],[0],[1],[1]])+mixer('soma',4,[[0,2],[1,3]])
    P='  - {type: Mixer, name: abre}\n'+''.join(f'  - {{type: Filter, channels: [{i}], names: [h{i}]}}\n' for i in range(4))+'  - {type: Mixer, name: soma}\n  - {type: Filter, channels: [0, 1], names: [vol]}\n'
    return F,M,P
def config(dev,F='',M='',P='',R=''):
    return dev+(f'filters:\n{F}' if F else '')+(f'mixers:\n{M}' if M else '')+(f'processors:\n{R}' if R else '')+(f'pipeline:\n{P}' if P else '')
def build(J,out,dev,version,fs=FS):
    """writes one config per mode; returns [(label, path)]"""
    os.makedirs(out,exist_ok=True); made=[]; car=next((m for m in J['modes'] if m['label']=='Carro afinado' and 'ir' in m),None)
    for i,m in enumerate(J['modes']):
        if 'ir' in m:
            w=os.path.abspath(f'{out}/{i}.wav'); wav(w,resample(taps(m),fs),fs); c=config(dev,*matrix(m,w,m['gain']))
            if m is car: car_w=w
        else: c=config(dev,f"  d:\n    type: Delay\n    parameters: {{delay: {round(J['delay']*fs/FS)}, unit: samples}}\n  vol:\n    type: Gain\n    parameters: {{gain: {m['gain']:.6f}, scale: linear}}\n",'','  - {type: Filter, channels: [0, 1], names: [d, vol]}\n')
        made.append((m['label'],c))
    if version>=4:
        ref=car or J['modes'][0]
        for k,(att,ms,lev) in RACE.items():
            F=biquad('lo_lp','Lowpass',250)+biquad('lo_hp','Highpass',250)+biquad('hi_lp','Lowpass',5000)+biquad('hi_hp','Highpass',5000); M=mixer('separa',2,[[0],[1],[0],[1],[0],[1]])+mixer('junta',6,[[0,2,4],[1,3,5]])
            R=f'  race:\n    type: RACE\n    parameters: {{channels: 6, channel_a: 2, channel_b: 3, attenuation: {att}, delay: {ms}, delay_unit: ms, subsample_delay: true}}\n'
            P='  - {type: Mixer, name: separa}\n  - {type: Filter, channels: [0, 1], names: [lo_lp]}\n  - {type: Filter, channels: [2, 3], names: [lo_hp, hi_lp]}\n  - {type: Filter, channels: [4, 5], names: [hi_hp]}\n  - {type: Processor, name: race}\n  - {type: Mixer, name: junta}\n'
            if car: f,mm,p=matrix(car,car_w,ref['gain']*lev)           # headphone preview: RACE first, then the simulated car
            else: f,mm,p=f"  d:\n    type: Delay\n    parameters: {{delay: {round(J['delay']*fs/FS)}, unit: samples}}\n  vol:\n    type: Gain\n    parameters: {{gain: {ref['gain']*lev:.6f}, scale: linear}}\n",'','  - {type: Filter, channels: [0, 1], names: [d, vol]}\n'
            made.append((k,config(dev,F+f,M+mm,P+p,R)))
    r=[]
    for i,(k,c) in enumerate(made):
        p=os.path.abspath(f'{out}/modo_{i+1}.yml'); open(p,'w',encoding='utf-8').write(c); r.append((k,p))
    return r

def find():
    for p in (os.path.abspath('camilladsp'),os.path.join(os.path.dirname(os.path.abspath(__file__)),'camilladsp'),os.path.expanduser('~/Downloads/camilladsp'),shutil.which('camilladsp')):
        if p and os.path.isfile(p): os.chmod(p,os.stat(p).st_mode|stat.S_IXUSR); return p
    sys.exit('Não encontro o camilladsp. Põe-no na mesma pasta deste programa.')
def devices():
    d=json.loads(subprocess.run(['system_profiler','SPAudioDataType','-json'],capture_output=True,text=True).stdout)
    return [(i['_name'],int(i.get('coreaudio_device_output',0) or 0),int(float(i.get('coreaudio_device_srate',0) or 0))) for g in d['SPAudioDataType'] for i in g.get('_items',[])]
def ask(q,n):
    while True:
        a=input(q).strip()
        if a.isdigit() and 1<=int(a)<=n: return int(a)-1
def main():
    if len(sys.argv)<2: sys.exit(__doc__)
    J=json.load(open(sys.argv[1],encoding='utf-8'))
    if J.get('type')!='xtc-filter' or J.get('version')!=2: sys.exit('Este ficheiro não é um filtro XTC da versão 2.')
    exe=find(); v=subprocess.run([exe,'--version'],capture_output=True,text=True).stdout.strip(); version=int(re.search(r'(\d+)\.',v)[1]); print(v)
    if version<3: sys.exit('Versão antiga. Descarrega a 4 em github.com/HEnquist/camilladsp/releases')
    if version<4: print('Esta versão não tem RACE: ficam só os modos do ficheiro.')
    D=devices(); bh=next((n for n,_,_ in D if 'BlackHole' in n),None)
    if not bh: sys.exit('Falta o BlackHole 2ch. Instala com:  brew install blackhole-2ch  e reinicia o Mac.')
    outs=[(n,f) for n,o,f in D if o and 'BlackHole' not in n]; print('\nPor onde queres ouvir?'); [print(f'  {i+1}. {n}  ({f/1000:g} kHz)') for i,(n,f) in enumerate(outs)]; to,fs=outs[ask('Número: ',len(outs))]
    if 0<fs<44100: sys.exit(f'{to} está em modo de chamada ({fs} Hz), com som de telefone. Em Definições do Sistema > Som > Entrada escolhe o microfone do Mac, fecha apps de chamadas e corre outra vez.')
    if len(sys.argv)>2: fs=int(sys.argv[2])
    fs=fs or FS; print(f'{to}, a {fs/1000:g} kHz. A preparar os filtros...')
    dev=f"devices:\n  samplerate: {fs}\n  chunksize: 2048\n  queuelimit: 4\n  target_level: 4096\n  enable_rate_adjust: true\n  adjust_period: 10\n  capture: {{type: CoreAudio, channels: 2, device: {json.dumps(bh)}}}\n  playback: {{type: CoreAudio, channels: 2, device: {json.dumps(to)}}}\n"
    modes=build(J,'camilla_xtc',dev,version,fs); act=os.path.abspath('camilla_xtc/ativo.yml')
    for k,p in modes:
        c=subprocess.run([exe,'--check',p],capture_output=True,text=True)
        if c.returncode: sys.exit(f'O CamillaDSP recusou o modo {k}:\n{c.stdout}{c.stderr}')
    input(f'\nAgora: Definições do Sistema > Som > Saída > {bh}, com o volume do Mac no máximo.\nBaixa primeiro o volume dos auscultadores ou do carro. O volume passa a ser esse.\nCarrega em Enter quando estiver.')
    shutil.copy(modes[0][1],act); log=open('camilla_xtc/registo.txt','w'); pr=subprocess.Popen([exe,'-l','info',act],stdout=log,stderr=log); order=None; now=0
    try:
        while True:
            time.sleep(.6)
            if pr.poll() is not None: 
                t=open('camilla_xtc/registo.txt').read().splitlines(); e=[l for l in t if ' ERROR ' in l or ' WARN ' in l]; print('O CamillaDSP parou. Motivo:\n'+'\n'.join(e or t[-12:])+f'\nSaída: {to}, {fs} Hz. O registo completo está em camilla_xtc/registo.txt'); break
            print('\n'+'   '.join(f"{'>' if (order or list(range(len(modes))))[i]==now else ' '}{i+1} {chr(65+i) if order else modes[i][0]}" for i in range(len(modes)))); a=input('Número = modo, c = modo cego / revelar, s = sair: ').strip().lower()
            if a=='s': break
            if a=='c':
                if order: print(', '.join(f'{chr(65+i)} = {modes[m][0]}' for i,m in enumerate(order))); order=None; continue
                order=list(range(len(modes))); random.SystemRandom().shuffle(order); a='1'
            if a.isdigit() and 1<=int(a)<=len(modes):
                now=order[int(a)-1] if order else int(a)-1; shutil.copy(modes[now][1],act+'.novo'); os.replace(act+'.novo',act); pr.send_signal(signal.SIGHUP)
    except (KeyboardInterrupt,EOFError): pass
    finally:
        if pr.poll() is None: pr.terminate(); pr.wait(5)
        print('\nParado. Volta a escolher a tua saída normal em Definições do Sistema > Som.')
if __name__=='__main__': main()
