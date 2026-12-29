"""Build CFD2_Results_Report.pdf - full results report (baseline
reconstruction + verification + advanced solvers)."""
import os
from PIL import Image as PILImage
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER, TA_LEFT
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph,
                                Spacer, Table, TableStyle, Image, KeepTogether,
                                HRFlowable)

W, H = A4
M = 1.9 * cm
CW = W - 2 * M          # content width

# ---------------------------------------------------------------- styles
body = ParagraphStyle('body', fontName='Helvetica', fontSize=9.3, leading=13,
                      alignment=TA_JUSTIFY, spaceAfter=5)
bullet = ParagraphStyle('bullet', parent=body, leftIndent=14, bulletIndent=4,
                        spaceAfter=3)
h1 = ParagraphStyle('h1', fontName='Helvetica-Bold', fontSize=14, leading=17,
                    spaceBefore=13, spaceAfter=6, textColor=colors.HexColor('#153a5e'))
h2 = ParagraphStyle('h2', fontName='Helvetica-Bold', fontSize=11, leading=14,
                    spaceBefore=9, spaceAfter=4, textColor=colors.HexColor('#153a5e'))
cap = ParagraphStyle('cap', fontName='Helvetica-Oblique', fontSize=8.2, leading=11,
                     alignment=TA_CENTER, spaceBefore=2, spaceAfter=8,
                     textColor=colors.HexColor('#444444'))
title = ParagraphStyle('title', fontName='Helvetica-Bold', fontSize=19, leading=23,
                       alignment=TA_CENTER, spaceAfter=4, textColor=colors.HexColor('#0f2f4e'))
subtitle = ParagraphStyle('subtitle', fontName='Helvetica', fontSize=11.5, leading=15,
                          alignment=TA_CENTER, textColor=colors.HexColor('#33526d'))
meta = ParagraphStyle('meta', fontName='Helvetica-Oblique', fontSize=9, leading=12,
                      alignment=TA_CENTER, textColor=colors.HexColor('#666666'))
tc = ParagraphStyle('tc', fontName='Helvetica', fontSize=8.4, leading=10.6,
                    alignment=TA_LEFT)
tcc = ParagraphStyle('tcc', parent=tc, alignment=TA_CENTER)

BLUE = colors.HexColor('#1f4e79')
LBLUE = colors.HexColor('#dce9f5')
GREY = colors.HexColor('#f2f2f2')

def img(path, width, caption=None):
    with PILImage.open(path) as im:
        w, h = im.size
    height = width * h / w
    flow = [Image(path, width=width, height=height)]
    if caption:
        flow.append(Paragraph(caption, cap))
    return flow

def table(header, rows, colw, aligns=None, highlight_last=0, fontsize=8.6):
    data = [[Paragraph(f'<b>{c}</b>', tcc) for c in header]]
    for r in rows:
        data.append([Paragraph(str(c), tc) for c in r])
    t = Table(data, colWidths=colw, repeatRows=1, hAlign='CENTER')
    style = [('BACKGROUND', (0, 0), (-1, 0), BLUE),
             ('TEXTCOLOR', (0, 0), (-1, 0), colors.white),
             ('GRID', (0, 0), (-1, -1), 0.4, colors.HexColor('#9db8cf')),
             ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
             ('TOPPADDING', (0, 0), (-1, -1), 3),
             ('BOTTOMPADDING', (0, 0), (-1, -1), 3),
             ('LEFTPADDING', (0, 0), (-1, -1), 5),
             ('RIGHTPADDING', (0, 0), (-1, -1), 5)]
    for i in range(1, len(data)):
        if i % 2 == 0:
            style.append(('BACKGROUND', (0, i), (-1, i), GREY))
    for k in range(1, highlight_last + 1):
        style.append(('BACKGROUND', (0, len(data) - k), (-1, len(data) - k), LBLUE))
    if aligns:
        for col, a in enumerate(aligns):
            style.append(('ALIGN', (col, 1), (col, -1), a))
    t.setStyle(TableStyle(style))
    return t

# ---------------------------------------------------------------- doc
out = 'CFD2_Results_Report.pdf'
doc = BaseDocTemplate(out, pagesize=A4, leftMargin=M, rightMargin=M,
                      topMargin=1.7 * cm, bottomMargin=1.7 * cm,
                      title='CFD Project 2 - Results Report',
                      author='CFD Project 2 reconstruction & advanced solvers')

def on_page(canv, d):
    canv.saveState()
    canv.setFont('Helvetica', 7.6)
    canv.setFillColor(colors.HexColor('#777777'))
    canv.drawString(M, H - 1.15 * cm, 'CFD Project 2 — Results Report')
    canv.drawRightString(W - M, H - 1.15 * cm, 'steady channel flow past a cylinder')
    canv.setStrokeColor(colors.HexColor('#bbbbbb'))
    canv.setLineWidth(0.5)
    canv.line(M, H - 1.3 * cm, W - M, H - 1.3 * cm)
    canv.line(M, 1.25 * cm, W - M, 1.25 * cm)
    canv.drawCentredString(W / 2, 0.9 * cm, f'{canv.getPageNumber()}')
    canv.restoreState()

frame = Frame(M, 1.45 * cm, CW, H - 3.0 * cm, id='main')
doc.addPageTemplates([PageTemplate(id='page', frames=[frame], onPage=on_page)])

E = []   # story

# ================================================================ title
E.append(Spacer(1, 6))
E.append(Paragraph('Computational Fluid Dynamics — Project 2', title))
E.append(Paragraph('Steady-State Flow in a 2-D Channel Containing a Cylinder', subtitle))
E.append(Spacer(1, 5))
E.append(Paragraph('Results Report: Code Reconstruction &amp; Verification, and<br/>'
                   'Advanced Linear Solvers (SLOR · ADI · Multigrid)', subtitle))
E.append(Spacer(1, 8))
E.append(HRFlowable(width='70%', thickness=1, color=BLUE, hAlign='CENTER'))
E.append(Spacer(1, 8))

E.append(Paragraph(
    '<b>Abstract.</b> The Project 2 code was reconstructed from the report PDF alone and verified '
    'against every solver number printed in it. The printed “SOR” ψ–ζ history was identified as '
    'ω = 1 Gauss–Seidel (28,206 iterations reproduced exactly), and SOR with the printed ω = 1.2 was '
    'shown to diverge. On this verified baseline, three advanced linear solvers — line-SOR (SLOR), '
    'Peaceman–Rachford ADI, and geometric multigrid — were added for both the ψ–ζ outer loop and the '
    'pressure Poisson solve. Each solver attacks <i>exactly the same discrete equations</i> (identical '
    'mesh, stencils, boundary conditions and unknown sets) and each converges to the verified reference '
    'solution; the Gauss–Seidel implementation reproduces it bit-for-bit. On the pressure equation '
    'SLOR(ω=1.9) cuts the work by 6× (29,006 → 4,857 iterations) and multigrid by 38× (765 V-cycles). '
    'On the coupled ψ–ζ system every strong ψ-solver plateaus near 11–12k outer iterations because the '
    'explicit vorticity march — not the ψ solve — limits the loop. All results were developed in '
    'Python/numba and mirrored 1:1 in MATLAB/Octave, with cross-validation to ≤ 2.5·10⁻¹⁰ relative.',
    body))

# ================================================================ 1
E.append(Paragraph('1&nbsp;&nbsp;Problem and objective', h1))
E.append(Paragraph(
    'The configuration (PDF pp. 1–7) is a plane channel L = H = 0.1 m with a cylinder of radius '
    'R = 0.02 m mounted on the bottom wall, inlet velocity U₀ = 1 m/s, Re = 10. A 121 × 101 mesh is '
    'generated by tanh stretching toward the cylinder in x and y (Fig. 1). The flow is solved with the '
    'streamfunction–vorticity formulation: ∇²ψ = −ζ with wall vorticity from the Thom formula, the '
    'vorticity transport equation marched explicitly, and — after convergence — a pressure Poisson '
    'equation ∇²p = ψ<sub>xx</sub>ψ<sub>yy</sub> − ψ<sub>xy</sub>² with Neumann walls, outlet p = 0 '
    'and one-sided stencils on the cylinder wall.', body))
E.append(Paragraph(
    'The original listings solve both Poisson systems by point Gauss–Seidel / SOR. The objective of '
    'this phase was to implement <b>SLOR</b> (line successive over-relaxation), <b>SLOR + ADI</b> '
    '(alternating-direction implicit, Peaceman–Rachford) and <b>geometric multigrid</b> as replacement '
    'linear solvers, under the strict requirement that they solve the <i>same discrete problems</i> — '
    'same unknown sets (including the pressure “skip-layer” rule and the Thom/wall stencils), same '
    'right-hand sides, same convergence test — so that only the algorithm differs and iteration counts '
    'are directly comparable.', body))

fig_row = Table([[Image('results/fig02_full_mesh.png', width=0.485 * CW, height=0.485 * CW * 0.62),
                  Image('results/fig01_cylinder_mesh.png', width=0.485 * CW, height=0.485 * CW * 0.62)]],
                colWidths=[0.5 * CW, 0.5 * CW])
fig_row.setStyle(TableStyle([('ALIGN', (0, 0), (-1, -1), 'CENTER'),
                             ('VALIGN', (0, 0), (-1, -1), 'MIDDLE')]))
E.append(fig_row)
E.append(Paragraph('Fig. 1 — Full 121 × 101 tanh-stretched mesh (left); detail of the cylinder '
                   'region with the staircase wall (right).', cap))

# ================================================================ 2
E.append(Paragraph('2&nbsp;&nbsp;Baseline: reconstruction &amp; verification against the PDF', h1))
E.append(Paragraph(
    'The PDF listing was reconstructed line-by-line (one parameterised implementation: ω = 1 gives the '
    'GS listing, ω = 1.2/1.6 the SOR listing) and run against every number printed in the report:', body))
E.append(table(
    ['Quantity', 'PDF', 'This work', 'Verdict'],
    [['ψ–ζ “SOR” iterations (p. 19)', '28,206', '<b>28,206 — exact</b>', 'all 28 printed checkpoints match'],
     ['Pressure GS iterations (p. 14)', '29,005', '29,006', '+1 iteration (libm last-ulp noise)'],
     ['Pressure SOR ω<sub>P</sub>=1.6 (p. 23)', '14,604', '<b>14,604 — exact</b>', 'reproduced'],
     ['ψ–ζ SOR ω = 1.2 (as printed)', '(implied converged)', '<b>diverges</b>', 'residual → ∞ at ≈ 3,400'],
     ['Physics checkpoints', '—', 'max ψ 0.100000 · max|ζ| 7498.64 · max u 1.7982 · p ∈ [−0.2248, 0.0327]', 'consistent']],
    colw=[4.6 * cm, 2.6 * cm, 4.6 * cm, 5.4 * cm]))
E.append(Spacer(1, 4))
E.append(Paragraph(
    '<b>Finding 1 — the printed “SOR” history is really Gauss–Seidel.</b> The 28,206-iteration history '
    'matches ω = 1 exactly, digit for digit. A genuine ω &gt; 1 diverges in this scheme: the Thom wall '
    'formula ζ<sub>w</sub> = −2(ψ<sub>int</sub> − ψ<sub>w</sub>)/dn² amplifies any over-relaxation '
    'overshoot of ψ by 1/dn² ≈ 10⁷ on the strongly stretched near-cylinder grid. Only ζ-only '
    'relaxation at ω = 1.05 converges, and it gains a mere 5% (26,870 iterations). SOR does pay off '
    'on the linear, well-conditioned pressure equation: ω<sub>P</sub> = 1.6 halves the work '
    '(29,006 → 14,604), reproduced exactly.', body))

# ================================================================ 3
E.append(Paragraph('3&nbsp;&nbsp;Advanced solvers implemented', h1))
E.append(Paragraph(
    'All three solvers were implemented twice, in Python/numba (development + benchmarks) and in '
    'MATLAB/Octave (<font face="Courier">project2_adv.m</font>), with identical algorithms:', body))
E.append(table(
    ['Solver', 'ψ equation (inside ψ–ζ loop)', 'pressure equation'],
    [['<b>SLOR</b>', 'x-lines then y-lines (SLOR-xy); Thomas tridiagonal solves on fluid segments, '
      'solid/skip nodes act as Dirichlet anchors; line diagonal b<sub>x</sub>+b<sub>y</sub>; '
      'relaxation ω applied to the line solution', 'x-lines (SLOR-x) over the active set; identical '
      'unknown set and iteration order as the point solver'],
     ['<b>ADI</b>', 'one Peaceman–Rachford pair per outer iteration (ρ = 10⁷) + two near-wall point '
      'sweeps to protect the Thom update', 'PR pairs with a 6-step geometric ρ-cycle, ρ<sub>min</sub> '
      '= 10⁴ … √(λ<sub>max,H</sub>λ<sub>max,V</sub>)'],
     ['<b>Multigrid</b>', 'V(2,2) per outer iteration; 5 semi-coarsened levels (121×101 → 8×7), '
      'rediscretised operators, distance-weighted transfers, homogeneous outlet extrapolation applied '
      'to the coarse error', 'same hierarchy; per-level active masks (skip-layer rule), homogeneous '
      'Neumann BCs on the error refreshed before each smoothing round']],
    colw=[2.2 * cm, 7.6 * cm, 7.4 * cm], fontsize=8.2))
E.append(Spacer(1, 4))
E.append(Paragraph(
    'Convergence is judged by the original code’s own criterion (max field change per iteration '
    '≤ 10⁻⁶), and every solver is additionally compared against the stored reference fields from the '
    'verified GS run.', body))

# ================================================================ 4
E.append(Paragraph('4&nbsp;&nbsp;Validation', h1))
E.append(Paragraph('<b>4.1&nbsp;&nbsp;Same discrete solution.</b> '
    'The GS implementation of the new code reproduces the reference fields <i>bit-identically</i> '
    '(max difference 0.0, and 28,206 / 29,006 iterations reproduced). All advanced solvers converge '
    'to the same discrete solution within the tolerance band — the same band (max|Δp| ≈ 10⁻²) in '
    'which the PDF’s own SOR and GS pressure fields differ:', body))
E.append(table(
    ['Solver (pressure)', 'iterations', 'max |p − p<sub>ref</sub>|', 'Solver (ψ–ζ)', 'outer iters', 'max |ψ − ψ<sub>ref</sub>|'],
    [['point GS ω=1', '29,006', '0 (exact)', 'point GS ω=1', '28,206', '0 (exact)'],
     ['point SOR ω=1.6', '14,604', '1.27·10⁻²', 'SLOR-xy ω=1.9', '11,607', '4.1·10⁻⁷'],
     ['SLOR-x ω=1.9', '4,857', '1.66·10⁻²', 'ADI ρ=10⁷', '11,647', '4.1·10⁻⁷'],
     ['ADI m=6, ρ<sub>min</sub>=10⁴', '5,568', '1.58·10⁻²', 'MG V(2,2)', '10,883', '4.1·10⁻⁷'],
     ['MG V(2,2)', '765', '1.76·10⁻²', '', '', '']],
    colw=[3.6 * cm, 2.0 * cm, 2.9 * cm, 3.2 * cm, 2.0 * cm, 3.5 * cm]))
E.append(Spacer(1, 4))
E.append(Paragraph('<b>4.2&nbsp;&nbsp;Python ↔ MATLAB/Octave cross-validation.</b> '
    'Identical short runs (20 ψ–ζ iterations + 30 pressure iterations) of '
    '<font face="Courier">project2_adv.m</font> in Octave and <font face="Courier">port_adv.py</font> '
    'in Python agree element-wise (relative to max(1,|ref|)) to:', body))
E.append(table(
    ['Solver', 'max rel. diff. ψ', 'max rel. diff. ζ', 'max rel. diff. p'],
    [['GS', '5.0·10⁻¹⁶', '7.9·10⁻¹³', '1.6·10⁻¹²'],
     ['SLOR', '1.2·10⁻¹⁵', '1.1·10⁻¹⁰', '3.6·10⁻¹²'],
     ['ADI', '5.6·10⁻¹⁶', '6.6·10⁻¹²', '1.6·10⁻¹²'],
     ['MG', '2.9·10⁻¹⁵', '2.5·10⁻¹⁰', '1.9·10⁻¹³']],
    colw=[3.2 * cm, 3.6 * cm, 3.6 * cm, 3.6 * cm], aligns=['LEFT', 'CENTER', 'CENTER', 'CENTER']))

# ================================================================ 5
E.append(Paragraph('5&nbsp;&nbsp;Benchmark results', h1))
E.append(Paragraph('<b>5.1&nbsp;&nbsp;Pressure Poisson equation</b> '
    '(reference: point GS, 29,006 iterations — PDF p. 14). Wall times on the numba development '
    'implementation, single core; a MATLAB run reproduces the iteration counts exactly.', body))
E.append(table(
    ['Solver', 'Iterations', 'vs GS', 'Wall time', 'max|p − p_ref|'],
    [['point GS (ω = 1)', '29,006', '1.0×', '5.8 s', '0 (exact)'],
     ['point SOR (ω = 1.6) — as printed in PDF', '14,604', '2.0×', '2.6 s', '1.27·10⁻²'],
     ['SLOR-x (ω = 1.0)', '20,970', '1.4×', '9.1 s', '8.9·10⁻³'],
     ['SLOR-x (ω = 1.7)', '8,073', '3.6×', '3.1 s', '1.55·10⁻²'],
     ['<b>SLOR-x (ω = 1.9)</b>', '<b>4,857</b>', '<b>6.0×</b>', '<b>1.8 s</b>', '1.66·10⁻²'],
     ['ADI (ρ-cycle m = 6, ρ_min = 10⁴)', '5,568', '5.2×', '6.3 s', '1.58·10⁻²'],
     ['<b>Multigrid V(2,2)</b>', '<b>765 cycles</b>', '<b>38×</b>', '4.2 s', '1.76·10⁻²']],
    colw=[6.8 * cm, 2.6 * cm, 1.9 * cm, 2.4 * cm, 3.5 * cm],
    aligns=['LEFT', 'CENTER', 'CENTER', 'CENTER', 'CENTER'], highlight_last=2))
E.append(Spacer(1, 4))
E.append(Paragraph('<b>5.2&nbsp;&nbsp;ψ–ζ outer loop</b> (reference: point GS, 28,206 outer '
    'iterations — PDF p. 19). One “iteration” = one full coupled update (ψ solve + BCs + ζ march):', body))
E.append(table(
    ['ψ-solver inside the loop', 'Outer iterations', 'Wall time'],
    [['point GS (ω = 1) — the PDF’s scheme', '28,206', '13.6 s'],
     ['SLOR-xy (ω = 1.0)', '12,656', '15.6 s'],
     ['SLOR-xy (ω = 1.7)', '11,772', '13.3 s'],
     ['<b>SLOR-xy (ω = 1.9)</b>', '<b>11,607</b>', '13.1 s'],
     ['ADI (ρ = 10⁷ + near-wall clean)', '11,647', '19.5 s'],
     ['<b>Multigrid V(2,2) per outer iteration</b>', '<b>10,883</b>', '59.9 s']],
    colw=[8.6 * cm, 3.6 * cm, 2.8 * cm], aligns=['LEFT', 'CENTER', 'CENTER'], highlight_last=1))
E.extend(img('results/fig15_advanced_solvers.png', CW,
             'Fig. 2 — Convergence histories and iteration ladder. Left: pressure Poisson equation. '
             'Middle: ψ–ζ outer loop — note every strong ψ-solver collapses onto one curve '
             '(ζ-march limited). Right: iterations to tol = 10⁻⁶ for all solvers.'))

# ================================================================ 6
E.append(Paragraph('6&nbsp;&nbsp;The converged solution', h1))
E.append(Paragraph(
    'All solvers deliver the same physics as the verified GS solution: mass is conserved exactly '
    '(max ψ = 0.100000 = U₀H), the wake accelerates to max u = 1.7982 around the cylinder, peak '
    'vorticity |ζ| = 7498.64 sits on the cylinder crown, and the pressure minimum p = −0.2248 occurs '
    'at the cylinder shoulder (Fig. 3).', body))
fig_row = Table([[Image('results/fig08_psi_contour.png', width=0.485 * CW, height=0.485 * CW * 0.90),
                  Image('results/fig12_p_contour.png', width=0.485 * CW, height=0.485 * CW * 0.90)]],
                colWidths=[0.5 * CW, 0.5 * CW])
fig_row.setStyle(TableStyle([('ALIGN', (0, 0), (-1, -1), 'CENTER'),
                             ('VALIGN', (0, 0), (-1, -1), 'MIDDLE')]))
E.append(fig_row)
E.append(Paragraph('Fig. 3 — Streamfunction (left) and pressure (right) of the converged solution.',
                   cap))

# ================================================================ 7
E.append(Paragraph('7&nbsp;&nbsp;Analysis: why each solver behaves as it does', h1))

E.append(Paragraph('7.1&nbsp;&nbsp;The ζ-march caps the ψ–ζ loop', h2))
E.append(Paragraph(
    'Replacing the ψ solve (point GS) by SLOR, ADI or multigrid removes 60% of the outer iterations '
    '(28,206 → ≈ 11,600) but then <i>every</i> solver hits the same wall: the explicit vorticity '
    'transport march and the Thom wall update propagate information one cell per iteration, and they '
    '— not the ψ equation — decide when the coupled system reaches 10⁻⁶. Consequently the best '
    'ψ-solver per iteration (multigrid) buys only 3% more outer iterations at ≈ 10× the per-iteration '
    'cost, and ω over-relaxation of the ψ lines is almost irrelevant (11,607 at ω = 1.9 vs 12,656 at '
    'ω = 1). The practical choice for the coupled system is <b>SLOR-xy</b>: same iteration count as '
    'the fancier methods at point-solver cost.', body))

E.append(Paragraph('7.2&nbsp;&nbsp;ADI on a strongly stretched grid is a stability problem', h2))
E.append(Paragraph(
    'The Peaceman–Rachford half-step treats the cross-direction coupling explicitly. Near the inlet '
    'the x-coupling is a<sub>x</sub> ≈ 5·10⁷ while the y-coupling is b<sub>y</sub> ≈ 3.6·10⁵ '
    '(cell aspect ratio ≈ 150). With ρ below ≈ 10⁴ the half-step amplifies by '
    '|a<sub>x</sub> − ρ| / |b<sub>y</sub> − ρ| ≈ 140 and the iteration explodes (errors of 10⁵⁶ '
    'within 400 steps). The working parameters are a ρ-cycle with ρ<sub>min</sub> = 10⁴ for the '
    'pressure equation (5,568 iterations — between SLOR 1.7 and 1.9) and a fixed ρ = 10⁷, plus two '
    'near-wall point sweeps per outer iteration, for the ψ–ζ loop: the PR pair leaves high-frequency '
    'noise near the cylinder which the Thom formula (1/dn² ≈ 10⁷) would otherwise inject into the ζ '
    'field.', body))

E.append(Paragraph('7.3&nbsp;&nbsp;Multigrid: textbook machinery, grid-specific factor', h2))
E.append(Paragraph(
    'On uniform or mildly stretched test grids the implementation converges at ×0.05–0.16 per '
    'V-cycle (e.g. a 121×101 uniform grid with a solid block: residual 10⁻¹⁶ in 19 cycles). On the '
    'project grid the factor is ≈ 0.98 per cycle — still convergent and still the iteration-count '
    'winner (765 cycles), but far from textbook. Three causes, in decreasing importance: '
    '(i) the tanh-stretched grid semi-coarsens poorly — odd fine nodes lie far from midway between '
    'coarse nodes, so even distance-weighted transfers misrepresent the smooth error; '
    '(ii) the Neumann walls are eliminated by one-sided difference formulas, so the coarse operators '
    'solve a slightly different problem near boundaries; '
    '(iii) the pressure source has a spike |S| ≈ 5.9·10⁵ in cells ≈ 1.2·10⁻³ wide at the '
    'inlet–top corner — the same stiffness that makes the point solvers need 29k iterations.', body))
E.append(Paragraph(
    'Getting the multigrid to this point required fixing four distinct bugs, each instructive: '
    'restriction must be <i>full weighting</i> (Pᵀ scaled by ¼ — unnormalised Pᵀ against '
    'rediscretised coarse operators overshoots corrections ×4 and diverges); zero-weight '
    'out-of-bounds reads in prolongation must be guarded (0 × garbage = NaN, which masqueraded as '
    'random divergence); the eliminated Neumann BCs must be refreshed <i>before</i> the sweeps — '
    'refreshing them after re-breaks the boundary-adjacent rows the sweeps just solved and leaves a '
    'spurious ≈ 10⁵ residual that pollutes the restricted residual; and the ψ outlet extrapolation '
    'is a <i>relation</i>, so the coarse-grid error must satisfy its homogeneous version '
    '(×0.85 → ×0.75 per cycle).', body))

# ================================================================ 8
E.append(Paragraph('8&nbsp;&nbsp;Conclusions', h1))
for txt in [
    '<b>Pressure equation:</b> use SLOR with ω = 1.9 — 4,857 iterations, 6× fewer than GS and the '
    'best wall-clock time. Multigrid needs the fewest iterations by far (765 V-cycles, 38×) at '
    'comparable wall time; it is the right choice if iterations are expensive (e.g. higher-order '
    'residuals or GPU). ADI with the tuned ρ-cycle is competitive (5,568) but sensitive: ρ &lt; 10⁴ '
    'diverges on this grid.',
    '<b>ψ–ζ system:</b> SLOR-xy is the practical winner — 11,607 outer iterations (2.4× fewer than '
    'GS) at point-solver cost per iteration. Stronger ψ-solvers cannot do better than ≈ 11k because '
    'the explicit ζ-march limits the loop; this also explains the PDF’s own stability finding that '
    'over-relaxation of the coupled point scheme diverges.',
    '<b>Reproducibility:</b> every result here is cross-validated twice — against the PDF’s printed '
    'numbers (baseline, exact) and between the Python and MATLAB implementations (≤ 2.5·10⁻¹⁰ '
    'relative).']:
    E.append(Paragraph('•&nbsp;&nbsp;' + txt, bullet))

# ================================================================ appendix
E.append(Paragraph('Appendix — reproducing the results', h1))
E.append(Paragraph(
    '<font face="Courier" size="8.3">python3 bench_ladder.py&nbsp;&nbsp;&nbsp;'
    '# full ladder → results/bench_ladder.txt<br/>'
    'python3 port_p2.py&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;'
    '# baseline verification + figures + summary<br/><br/>'
    'MATLAB / Octave:<br/>'
    'r = project2_adv(\'SLOR\');&nbsp;&nbsp;% ω = 1.9 (defaults as benchmarked)<br/>'
    'r = project2_adv(\'ADI\');&nbsp;&nbsp;&nbsp;% ρ = 10⁷ / cycle m = 6, ρ_min = 10⁴<br/>'
    'r = project2_adv(\'MG\');&nbsp;&nbsp;&nbsp;&nbsp;% V(2,2), 5 levels<br/>'
    'r = project2_adv(\'GS\');&nbsp;&nbsp;&nbsp;&nbsp;% reference (matches port_p2.py bit-for-bit)<br/>'
    'verify_project2&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;% baseline cross-check vs the PDF</font>', body))
E.append(Paragraph(
    'Files: <font face="Courier" size="8.3">project2_adv.m / port_adv.py</font> (solvers), '
    '<font face="Courier" size="8.3">bench_ladder.py</font> (benchmark), '
    '<font face="Courier" size="8.3">results/bench_ladder.txt</font> (raw ladder), '
    '<font face="Courier" size="8.3">results/summary.txt</font> (verification log), '
    '<font face="Courier" size="8.3">results/fields.npz</font> (reference fields), '
    '<font face="Courier" size="8.3">README.md</font> (full documentation).', body))

doc.build(E)
print('wrote', out, f'({os.path.getsize(out)/1024:.0f} KiB)')
