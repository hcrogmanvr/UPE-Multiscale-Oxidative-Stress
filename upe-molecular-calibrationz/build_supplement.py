from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent; d=Document(); sec=d.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11);sec.top_margin=Inches(.7);sec.bottom_margin=Inches(.7);sec.left_margin=Inches(.78);sec.right_margin=Inches(.78)
for name in ['Normal','Caption']:
 s=d.styles[name];s.font.name='Cambria';s.font.size=Pt(11 if name=='Normal' else 9.5);s.paragraph_format.space_after=Pt(5);s.paragraph_format.line_spacing=1.06
for name,size in [('Title',22),('Heading 1',16),('Heading 2',12)]:
 s=d.styles[name];s.font.name='Cambria';s.font.size=Pt(size);s.font.color.rgb=RGBColor.from_string('183B55');s.paragraph_format.space_before=Pt(6);s.paragraph_format.space_after=Pt(5)
def h(t):d.add_heading(t,1)
def p(t):d.add_paragraph(t)
def table(head,rows,widths=None):
 t=d.add_table(rows=1,cols=len(head));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False;t.style='Table Grid'
 if widths:
  for c,w in zip(t.columns,widths):c.width=Inches(w)
 for i,v in enumerate(head):t.rows[0].cells[i].text=v
 for row in rows:
  for c,v in zip(t.add_row().cells,row):c.text=str(v)
 for ri,row in enumerate(t.rows):
  trPr=row._tr.get_or_add_trPr(); trPr.append(OxmlElement('w:cantSplit'))
  if ri==0:trPr.append(OxmlElement('w:tblHeader'))
  for i,c in enumerate(row.cells):
   if widths:c.width=Inches(widths[i])
   c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
   for pp in c.paragraphs:
    pp.paragraph_format.space_after=Pt(2);pp.paragraph_format.space_before=Pt(2);pp.paragraph_format.line_spacing=1.0
    for r in pp.runs:r.font.size=Pt(9.5);r.bold=ri==0
   if ri==0:
    sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E5EDF3');c._tc.get_or_add_tcPr().append(sh)
 d.add_paragraph().paragraph_format.space_after=Pt(0)
 return t
# Native structured OMML math. Each argument can be a run or nested object.
def el(n,*kids):
 x=OxmlElement('m:'+n)
 for k in kids:x.append(k)
 return x
def r(s):
 x=el('r');y=el('t');y.text=str(s);x.append(y);return x
def arg(n,v):return el(n,*(v if isinstance(v,list) else [r(v) if isinstance(v,str) else v]))
def sub(a,b):return el('sSub',arg('e',a),arg('sub',b))
def sup(a,b):return el('sSup',arg('e',a),arg('sup',b))
def frac(a,b):return el('f',arg('num',a),arg('den',b))
def eq(n,*v):
 pp=d.add_paragraph();pp.paragraph_format.space_after=Pt(5);pp.paragraph_format.tab_stops.add_tab_stop(Inches(6.85),WD_ALIGN_PARAGRAPH.RIGHT if False else __import__('docx').enum.text.WD_TAB_ALIGNMENT.RIGHT)
 om=el('oMath',*[r(x) if isinstance(x,str) else x for x in v]);pp._p.append(om);pp.add_run('\t(S7.'+str(n)+')');return pp
def fig(n,file,caption,w=5.3):
 pp=d.add_paragraph();pp.alignment=WD_ALIGN_PARAGRAPH.CENTER;pp.add_run().add_picture(str(P/'figures'/file),width=Inches(w));pp.paragraph_format.space_after=Pt(2);d.add_paragraph('Figure S'+str(n)+'. '+caption,style='Caption')
def page():d.add_page_break()
d.add_heading('S7. Independent literature-constrained molecular parameterization and photophysical benchmarking',0)
p('Companion to BBREP-D-26-01687 | Supplementary analysis')
p('The objective is to constrain reference molecular quantities without fitting the A549 photon-count observations. The molecular calculations complement, rather than replace, the reduced-model calibration in the main manuscript. They do not demonstrate a uniquely quantum mechanism or provide species-specific intracellular calibration.')
h('S7.1. Evidence classification and source conditions')
p('Table S3. Reference molecular inputs. Reported uncertainties are retained as published; their endpoints are not treated as a probability distribution or as biological confidence intervals.')
table(['Quantity','Reference value','Evidence and context'],[['Triplet acetone lifetime','13 ± 2 µs','Water; probe-based time-correlated counting [S3]. Oxygenation not confirmed.'],['Carbonyl emission','≈430 nm','Spectral assignment in chemical/enzymatic experiments [S4]'],['Singlet oxygen emission','1270 nm','Monomolecular emission [S2, S4]'],['Singlet oxygen lifetime','3.5 ± 0.1 µs (H₂O); 68.9 ± 1.4 µs (D₂O)','Air-saturated, room-temperature solvents [S6]'],['Singlet oxygen radiative rate','0.25 s⁻¹ (H₂O); 0.22 s⁻¹ (D₂O)','Secondary literature values [S7]'],['Direct chemical formation','0.13 ± 0.02','LAOOH + HOCl, plateau at physiological pH [S2]'],['Acetone formation flux','0.19 µM/min','Literature estimate, HRP/IBAL system [S4]'],['Energy-transfer fraction','0.25','Class-level scenario from 0.2–0.3 for aliphatic ketones [S5]'],['Carbonyl radiative rate; oxygen quenching','100 s⁻¹; 3 × 10⁹ M⁻¹s⁻¹','Assumed, not measured for matched solution'],['Formation, collection, volume','0.01; 0.01; 20 µL','Illustrative; not A549 parameters']],[1.75,1.65,3.45])
p('MC5: prior input templates for acetone, acetaldehyde, hexanal, MDA and 4-HNE are archived. No triplet energies, spin–orbit coupling, or radiative transition moments were newly computed. The QM8 singlet model is not used to infer these quantities.')
page();h('S7.2. Molecular kinetics and radiative branching')
p('Let C and D denote triplet-carbonyl and singlet-oxygen molecule counts, respectively. J_C and J_D are source fluxes in molecules/s. O is dissolved oxygen in mol/L. The direct chemical oxygen source is a separate branch; it must not be counted again as carbonyl-mediated sensitization.')
eq(1,frac([r('d'),sub('n','C')],'dt'),'=',sub('J','C'),'−',sub('K','C'),sub('n','C'))
eq(2,sub('K','C'),'=',frac('1',sub('τ','C,ref')),'+',sub('k','q'),'O')
eq(3,frac([r('d'),sub('n','Δ')],'dt'),'=',sub('J','Δ'),'+',sub('η','ET'),sub('k','q'),'O',sub('n','C'),'−',sub('K','Δ'),sub('n','Δ'))
eq(4,sub('K','Δ'),'=',frac('1',sub('τ','Δ')),',  ',sub('Y','Δ'),'=',sub('Γ','r,Δ'),sub('τ','Δ'))
eq(5,sub('Y','C'),'=',frac(sub('Γ','r,C'),sub('K','C')),',  ',sub('Y','C→Δ'),'=',frac([sub('η','ET'),sub('k','q'),r('O')],sub('K','C')),sub('Y','Δ'))
eq(6,sub('I','det'),'=B+',sub('ε','C'),sub('J','C'),sub('Y','C'),'+',sub('ε','Δ'),'(',sub('J','Δ'),sub('Y','Δ'),'+',sub('J','C'),sub('Y','C→Δ'),')')
p('The lifetime reference is provisionally treated as a zero-added-quenching baseline; this is not a verified oxygen-free lifetime. The carbonyl radiative rate and bimolecular quenching coefficient remain assumed. Oxygen transfer is incoherent. The detected intensity uses separate efficiencies for visible and 1270-nm emission.')
p('Table S4. Derived reference oxygen parameters.')
table(['Solvent','Total rate (s⁻¹)','Radiative yield','Direct-path cross-study yield'],[['H₂O','285,714','8.750 × 10⁻⁷','1.138 × 10⁻⁷'],['D₂O','14,514','1.516 × 10⁻⁵','1.971 × 10⁻⁶']],[1.1,1.6,1.8,2.35])
p('The H₂O direct-path product combines the LAOOH–HOCl yield [S2] with separately compiled decay parameters [S6, S7]. Using formation endpoints 0.11–0.15 and lifetime endpoints 3.4–3.6 µs at fixed radiative rate yields 9.35 × 10⁻⁸ to 1.35 × 10⁻⁷ photons per precursor on the reported yield basis. The D₂O value is a counterfactual cross-solvent product, not an experimental D₂O reaction yield.')
page();h('S7.3. Oxygen dependence and external cell-free comparisons')
fig(3,'oxygen_yield.png','Conditional photon yields per triplet for an imposed oxygen sweep. Singlet oxygen parameters are for water; the source is fixed. The zero-oxygen point describes the added-quenching scenario.',5.1)
p('At 200 µM O₂ the calculated carbonyl lifetime is 1.477 µs, visible yield 1.477 × 10⁻⁴ and sensitized NIR yield 1.939 × 10⁻⁷ per triplet. The visible yield is 8.8-fold lower than at zero added oxygen. The NIR yield rises monotonically under the fixed-source assumptions.')
p('In the published TMD experiment [S4, Fig. 2], oxygen purging decreased visible emission but also slightly decreased NIR emission. The model agrees with the first direction and fails the second. Constant source strength and constant sensitization efficiency cannot reproduce both observations. Solvent-dependent reaction and quenching kinetics are not captured by this aqueous reference scenario.')
p('Table S5. Cross-study lifetime comparison against Lee et al. [S8, Table 2]. The 3.5 µs reference is not fitted to these values.')
table(['System','Measured (µs)','Reference (µs)','Relative error'],[['Cl-e6, water','3.7','3.5','−5.4%'],['T4SP, water','4.4','3.5','−20.5%'],['AlPcS4, water','4.3','3.5','−18.6%'],['Cl-e6, water + 5% FBS','0.4','3.5','+775%']],[2.65,1.35,1.35,1.5])
p('The serum challenge corresponds to an extra effective decay rate of 2.214 × 10⁶ s⁻¹ relative to the reference. This is an inferred difference, not an independently measured serum quenching constant. No absolute calibrated emission trajectory was available for prospective validation.')
page();h('S7.4. Species-resolved lipid precursor dynamics')
p('The four propagation constants are solution-phase values from Xu et al. [S1]: LA 62, AA 197 ± 13, EPA 249 ± 16 and DHA 334 ± 37 M⁻¹s⁻¹ in benzene at 37 °C. The four lipids are assigned equal starting concentrations of 100 µM for a controlled comparison. A prescribed radical trace is used; this is not a closed ROS balance.')
eq(7,sub('F','i'),'=',sub('k','p,i'),'[',sub('LOO','i'),'•][',sub('LH','i'),']')
eq(8,frac([r('d'),sub('L','i')],'dt'),'=−',sub('F','i'),',  ',frac([r('d'),sub('H','i')],'dt'),'=',sub('F','i'),'−',sub('k','d'),sub('H','i'))
eq(9,sub('J','C'),'=',sub('N','A'),'V',sub('Φ','C'),sub('k','d'),'Σ',sub('H','i'))
p('H_i is hydroperoxide concentration; L_i is parent lipid concentration. The imposed radical trace is 0.1 nM + 10 nM exp[−((t−600 s)/180 s)²]; decomposition 0.003 s⁻¹, formation fraction 0.01, volume 20 µL. An adaptive ODE solver uses rtol 10⁻¹⁰ and atol 10⁻¹⁶ M, output every second. Accumulated decomposition closes the lipid inventory; maximum residual 6.78 × 10⁻²⁰ M. This is an inventory identity in the simplified network, not elemental conservation.')
fig(4,'lipid_dynamics.png','Computed hydroperoxide histories using equal initial lipid concentrations and the assumed radical forcing. Absolute biological concentrations are not inferred.',4.7)
p('The peak source is 5.330 × 10⁷ triplets/s. For the molecular impulse cascade, the integrated numerical response agrees with the exact matrix inverse to 3.82 × 10⁻⁶ maximum relative error (200 µs window, 10 ns sampling). This validates the numerical integral, not the molecular coefficients.')
page();h('S7.5. Dimensional photon budgets and integrated predictions')
fig(5,'dynamic_visible.png','Predicted visible counts for four imposed oxygen values at 1% overall visible detection efficiency. No A549 data used for these forward scenarios.',5.2)
table(['O₂ (µM)','Peak visible cps','Peak emitted NIR photons/s'],[['10','498.46','3.271'],['50','234.87','7.707'],['200','78.73','10.334'],['500','33.80','11.090']],[1.6,2.1,3.15])
p('The reported estimated HRP/IBAL production rate [S4] corresponds to 3.814 × 10¹⁰ triplets/s after scaling to the illustrative 20 µL volume. At 200 µM oxygen the conditional water calculation gives 5.634 × 10⁶ visible photons/s and 7.395 × 10³ NIR photons/s. Using D₂O oxygen relaxation alone changes the latter to 1.281 × 10⁵ photons/s; source and carbonyl parameters are held fixed counterfactually. Neither is a reproduction of the original HRP intensity; matched reaction volume, quenching, collection and absolute counts are lacking.')
p('The independent LOX studies [S9, S10] reported 1.3 × 10⁻⁹ photons/O₂ consumed for isobutanal and 10⁻¹⁰ for unsensitized PUFA oxidation. Dividing by the illustrative visible yield at 200 µM gives 8.80 × 10⁻⁶ and 6.77 × 10⁻⁷ required triplets per O₂ consumed, respectively. This is a conditional inverse budget, not an independent fit or a lipid-decomposition yield. Sensitizer-containing reactions have different emission mechanisms and are not validated by this calculation.')
page();h('S7.6. A549 compatibility and identifiability')
p('The previously digitized A549 series contains 45 distinct median observations (5–28 cps) [S11]. They are used only to calculate a required excitation flux under hypothetical visible attribution, background and detector efficiency. No independent cellular precursor flux is available, so this is an inverse compatibility calculation, not a prediction or calibration of a molecular source.')
eq(10,sub('J','C,req'),'=',frac([sub('I','obs'),r('−B')],[sub('ε','C'),sub('Y','C')]))
p('For 5 cps background, 1% efficiency and 200 µM oxygen the required source is 0–1.557 × 10⁷ triplets/s across the 45 observations. The peak forward source from the illustrative lipid model is larger than this conditional requirement; the different experimental settings preclude a quantitative fit. Nine combinations (background 0, 5, 8 cps and efficiency 0.1%, 1%, 10%) are archived; negative net counts are marked undefined, not silently clipped. No NIR signal is attributed to the A549 PMT.')
eq(11,sub('I','vis'),'−B=',sub('ε','C'),sub('Φ','C'),sub('Y','C'),sub('J','prec'))
p('With fixed source shape, log sensitivities to precursor amplitude, formation yield, detector efficiency and molecular yield are identical. The 45 × 4 log-sensitivity matrix of the net signal has rank 1. Independent molecular yield constraints reduce—but do not eliminate—the degeneracy. An actual precursor flux, collection calibration, and optical attribution are needed.')
h('S7.7. Scenario uncertainty')
p('An 8192-point Latin hypercube independently varies 9 inputs: acetone lifetime 11–15 µs, carbonyl radiative rate 10–1000 s⁻¹, quenching coefficient 10⁹–10¹⁰ M⁻¹s⁻¹, energy-transfer fraction 0.2–0.3, oxygen lifetime 3.4–3.6 µs, oxygen 10–300 µM, formation fraction 0.001–0.1, efficiency 0.001–0.1, precursor flux 10⁸–10¹⁰ s⁻¹. Rates, oxygen, yield, efficiency and flux use log-uniform scenarios except lifetimes and transfer fraction. Seed 2026. No inferred probability distributions or biological confidence intervals.')
table(['Output','2.5th','Median','97.5th'],[['Visible yield/triplet','1.78 × 10⁻⁵','3.46 × 10⁻⁴','5.57 × 10⁻³'],['NIR yield/triplet','4.10 × 10⁻⁸','1.47 × 10⁻⁷','2.31 × 10⁻⁷'],['Visible cps','0.162','35.74','7,443'],['NIR photons/s','0.0332','1.310','51.20']],[2.35,1.5,1.5,1.5])
p('Spearman associations with visible counts: precursor flux 0.477, collection 0.470, carbonyl radiative rate 0.466, formation 0.460, dissolved oxygen −0.233. These are marginal rank associations, not variance-based Sobol effects. The wide scenario interval makes biological inference from counts alone untenable.')
page();h('S7.8. Scope of molecular calibration and reproducibility')
fig(6,'uncertainty.png','Conditional visible count distribution on a log scale across the 8192 LHS cases.',4.8)
p('The reference oxygen branch has measured lifetime constraints and reaction-specific formation yields. The carbonyl branch has a measured aqueous lifetime reference and spectral assignment, but its radiative rate, oxygen-specific quenching coefficient, formation fraction and actual A549 excitation flux remain uncertain. The model reproduces the order of magnitude of plain-water oxygen lifetimes, fails the serum transfer challenge and fails the NIR direction in the oxygen-purge challenge. These negative comparisons establish the limits of the model.')
p('The associated repository includes the original parameter evidence ledger, executable analysis, complete numerical outputs and figures, the preceding BBREP revision archive, and prepared but unexecuted electronic-structure inputs. The numerical flux, positivity, yield and rank checks are reproducible using run.py and verify.py. No new quantum chemistry or experimental measurement was performed.')
page();h('S7 references')
refs=(P/'data/references.md').read_text().splitlines()
for line in refs:
 if line and line[0].isdigit() and '. ' in line:
  num,txt=line.split('. ',1); txt=txt.split(' — ')[0]; d.add_paragraph('[S'+num+'] '+txt).paragraph_format.space_after=Pt(8)
p('Complete source locations, reported conditions, evidence labels, and interpretation notes are in data/references.md and data/parameters.csv in the accompanying repository.')
# Remove any title-style border inherited from template.
for sty in d.styles:
 if sty.name=='Title':
  for item in sty.element.xpath('.//w:pBdr'):item.getparent().remove(item)
# page numbers
fp=sec.footer.paragraphs[0];fp.alignment=WD_ALIGN_PARAGRAPH.RIGHT;fp.add_run('S7 | '); fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');fp._p.append(fld)
path=P/'docs'/'BBREP_S7_Molecular_Calibration.docx';d.save(path); print(path)
