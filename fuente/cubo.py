import json,subprocess
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors
# codes from the detector's own dictionary
d=json.loads(subprocess.check_output(['node','-e',"const {AR}=require('js-aruco2').AR||{};const m=require('js-aruco2');const D=m.AR.DICTIONARIES.ARUCO_MIP_36h12;console.log(JSON.stringify(D.codeList.slice(0,24).map(c=>typeof c==='string'?c:'0x'+c.toString(16))))"]))
bits=[format(int(c,16) if isinstance(c,str) else c,'036b') for c in d]
W,H=A4
c=canvas.Canvas('cubo_imprimible.pdf',pagesize=A4)
S=60*mm; x0=(W-3*S)/2; y0=14*mm
cols=['#d32f2f','#1565c0','#2e7d32','#ef6c00','#6a1b9a','#00838f']
# net: column, row (row 0 = bottom)
faces=[(1,3),(0,2),(1,2),(2,2),(1,1),(1,0)]
def marker(x,y,s,b):
    m=s/8
    c.setFillColor(colors.black); c.rect(x,y,s,s,stroke=0,fill=1)
    c.setFillColor(colors.white)
    for i,v in enumerate(b):
        if v=='1':
            r,k=divmod(i,6); c.rect(x+(k+1)*m,y+s-(r+2)*m,m,m,stroke=0,fill=1)
# glue tabs
def tab(p):
    c.setFillColor(colors.HexColor('#e0e0e0')); c.setStrokeColor(colors.grey); c.setLineWidth(.6)
    q=c.beginPath(); q.moveTo(*p[0]); [q.lineTo(*a) for a in p[1:]]; q.close(); c.drawPath(q,fill=1,stroke=1)
T=9*mm; k=6*mm
def edge(col,row,side):
    x=x0+col*S; y=y0+row*S
    if side=='L': tab([(x,y),(x-T,y+k),(x-T,y+S-k),(x,y+S)])
    if side=='R': tab([(x+S,y),(x+S+T,y+k),(x+S+T,y+S-k),(x+S,y+S)])
    if side=='T': tab([(x,y+S),(x+k,y+S+T),(x+S-k,y+S+T),(x+S,y+S)])
for e in [(1,3,'L'),(1,3,'R'),(1,3,'T'),(0,2,'L'),(2,2,'R'),(1,1,'L'),(1,1,'R')]: edge(*e)
for n,(col,row) in enumerate(faces):
    x=x0+col*S; y=y0+row*S
    c.setFillColor(colors.white); c.setStrokeColor(colors.grey); c.setLineWidth(.6); c.rect(x,y,S,S,fill=1,stroke=1)
    c.setStrokeColor(colors.HexColor(cols[n])); c.setLineWidth(1.8*mm); c.rect(x+1.2*mm,y+1.2*mm,S-2.4*mm,S-2.4*mm,fill=0,stroke=1)
    ms=22*mm
    for j,(dx,dy) in enumerate([(5.5,32.5),(32.5,32.5),(5.5,5.5),(32.5,5.5)]):
        marker(x+dx*mm,y+dy*mm,ms,bits[n*4+j])
    c.setFillColor(colors.HexColor(cols[n])); c.setFont('Helvetica-Bold',11); c.drawCentredString(x+S/2,y+S/2-4,str(n+1))
c.setFillColor(colors.black); c.setFont('Helvetica-Bold',15); c.drawString(8*mm,H-14*mm,'CUBO AR')
c.setFont('Helvetica',8)
for i,t in enumerate(['Imprime al 100 % en cartulina.','Recorta el contorno.','Dobla por las líneas.','Pega las pestañas grises.']):
    c.drawString(8*mm,H-20*mm-i*4.2*mm,f'{i+1}. {t}')
c.drawString(W-60*mm,H-14*mm,'Nombre: ____________________')
c.drawString(W-60*mm,H-22*mm,'Grado y sección: ____________')
c.save()
