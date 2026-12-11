"""Trial: typeset the main text (sections 1-5) of the TFEB report in two columns, to save pages.
Usage: make_twocolumn_trial.py SRC_REPORT_DIR OUT_DIR   (OUT_DIR must not exist). SRC is never modified.
Record of the 2026-12-11 conversion: it expects the single-column sources that preceded it and fails its asserts on
sources that already contain the conversion, so the committed report sources are its output, not its input."""
import re, sys, shutil, os
SRC, OUT = sys.argv[1], sys.argv[2]
assert not os.path.exists(OUT)
shutil.copytree(SRC, OUT, ignore=shutil.ignore_patterns(
    "build", "main.pdf", "main.aux", "main.bbl", "main.blg", "main.log", "main.out", "main-blx.bib",
    "main.run.xml", "submission*", "*.xdv"))
def rd(p): return open(f"{OUT}/{p}", encoding="utf-8").read()
def wr(p, s): open(f"{OUT}/{p}", "w", encoding="utf-8").write(s)
def sub1(s, old, new):
    assert s.count(old) == 1, (s.count(old), old[:80])
    return s.replace(old, new)
def star(s, start_marker, env):           # turn the float that contains start_marker into its starred form
    i = s.index(start_marker); j = s.index(f"\\end{{{env}}}", i)
    return s[:j] + f"\\end{{{env}*}}" + s[j+len(f"\\end{{{env}}}"):]

# ---------------- main.tex
m = rd("main.tex")
m = sub1(m, "\\begin{document}\n\\maketitle\n\\input{sections/abstract}", r"""\makeatletter
\newcommand\TwoColOn{%
  \let\oldnormalsize\normalsize\let\oldsmall\small\let\oldfootnotesize\footnotesize
  \let\oldsection\section\let\oldsubsection\subsection
  \renewcommand\normalsize{\@setfontsize\normalsize\@xpt{12}}%
  \renewcommand\small{\@setfontsize\small{8.5}{10}}%
  \renewcommand\footnotesize{\@setfontsize\footnotesize\@viiipt{9.5}}%
  \renewcommand\section{\@startsection{section}{1}{\z@}{-2.6ex \@plus -1ex \@minus -.2ex}{1.4ex \@plus.2ex}{\normalfont\large\bfseries\raggedright\hyphenpenalty=10000\exhyphenpenalty=10000 }}%
  \renewcommand\subsection{\@startsection{subsection}{2}{\z@}{-2.2ex \@plus -1ex \@minus -.2ex}{1ex \@plus.2ex}{\normalfont\normalsize\bfseries\raggedright\hyphenpenalty=10000\exhyphenpenalty=10000 }}%
  \setlength\columnsep{1.6em}\setlength\parindent{1.1em}\normalsize}
\newcommand\TwoColOff{\FloatBarrier\onecolumn
  \let\normalsize\oldnormalsize\let\small\oldsmall\let\footnotesize\oldfootnotesize
  \let\section\oldsection\let\subsection\oldsubsection
  \normalsize\setlength\parindent{2em}\restoregeometry}
\makeatother
\renewcommand{\dbltopfraction}{0.9}\renewcommand{\dblfloatpagefraction}{0.7}\setcounter{dbltopnumber}{3}
\makeatletter\setlength{\@fpbot}{0pt plus 1fil}%
\setlength{\@dblfptop}{0pt}\setlength{\@dblfpsep}{14pt}\setlength{\@dblfpbot}{0pt plus 1fil}\makeatother
\begin{document}
\newgeometry{left=0.8in,right=0.8in,top=0.85in,bottom=0.85in}
\makeatletter
\twocolumn[\@maketitle\input{sections/abstract}]
\thispagestyle{plain}
\makeatother
\TwoColOn""")
m = sub1(m, "\\input{sections/declarations}\n\\FloatBarrier\n\\printbibliography",
            "\\input{sections/declarations}\n\\TwoColOff\n\\printbibliography")
wr("main.tex", m)

# ---------------- design.tex
s = rd("sections/design.tex")
s = sub1(s, "\\includegraphics[width=0.88\\textwidth]{images/B/fusion-cassettes.pdf}", "\\includegraphics[width=\\columnwidth]{images/B/fusion-cassettes.pdf}")
s = sub1(s, "\\includegraphics[width=0.72\\textwidth,height=0.3\\textheight,keepaspectratio]{images/B/cloning-workflow-imagegen-v3.pdf}",
            "\\includegraphics[width=\\columnwidth]{images/B/cloning-workflow-imagegen-v3.pdf}")
s = sub1(s, "genotype-by-condition/time", "genotype-by-condition/\\allowbreak time")
s = sub1(s, "\\FloatBarrier\n", "")
pat = re.compile(r"\\small\n\\begin\{longtable\}\{([^\n]*)\}\n\\caption\{([^\n]*?)\}\\label\{([^}]*)\}\\\\\n(\\toprule[^\n]*\n)\\midrule\\endfirsthead\n[^\n]*\n\\midrule\\endhead\n\\bottomrule\\endfoot\n(.*?)\\end\{longtable\}\n\\normalsize\n", re.S)
def lt2t(s, cols):
    mo = pat.search(s); assert mo
    spec, cap, lab, head, body = mo.groups()
    new = (f"\\begin{{table*}}[!t]\\centering\\small\n\\caption{{{cap}}}\\label{{{lab}}}\n"
           f"\\begin{{tabular}}{{{cols}}}\n{head}\\midrule\n{body}\\bottomrule\n\\end{{tabular}}\n\\end{{table*}}\n")
    return s[:mo.start()] + new + s[mo.end():]
s = lt2t(s, r"L{0.17\textwidth}L{0.36\textwidth}L{0.40\textwidth}")
wr("sections/design.tex", s)

# ---------------- results-cell.tex
s = rd("sections/results-cell.tex")
s = lt2t(s, r"L{0.17\textwidth}L{0.35\textwidth}L{0.40\textwidth}")
s = sub1(s, "\\begin{table}[htbp]\\centering\\small\n\\caption{Possible extension outcomes", "\\begin{table*}[!t]\\centering\\small\n\\caption{Possible extension outcomes")
s = sub1(s, "\\end{tabularx}\n\\end{table}", "\\end{tabularx}\n\\end{table*}")
wr("sections/results-cell.tex", s)

# ---------------- results-cloning.tex
s = rd("sections/results-cloning.tex")
s = sub1(s, "\\begin{tabularx}{\\textwidth}{@{}L{3.2cm}YYY@{}}", "\\begin{tabularx}{\\columnwidth}{@{}L{2.5cm}YYY@{}}")
s = sub1(s, "HindIII/BamHI digest \\\\", "HindIII/\\allowbreak BamHI digest \\\\")
s = sub1(s, "\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=0.8\\textwidth]{images/B/predicted-bands.pdf}",
            "\\begin{figure}[!t]\n\\centering\n\\includegraphics[width=\\columnwidth]{images/B/predicted-bands.pdf}")
s = sub1(s, "\\FloatBarrier\n", "")
wr("sections/results-cloning.tex", s)

# ---------------- research-extension.tex
s = rd("sections/research-extension.tex")
s = sub1(s, "\\begin{table}[htbp]\\centering\\small\n\\caption{Research constructs", "\\begin{table*}[!t]\\centering\\small\n\\caption{Research constructs")
s = star(s, "\\label{tab:research-constructs}", "table")
s = sub1(s, "\\begin{tabularx}{\\textwidth}{L{0.27\\textwidth}L{0.13\\textwidth}Y}", "\\begin{tabularx}{\\textwidth}{L{0.22\\textwidth}L{0.12\\textwidth}Y}")
s = sub1(s, "\\begin{tabularx}{\\textwidth}{L{0.57\\textwidth}L{0.14\\textwidth}Y}", "\\begin{tabularx}{\\columnwidth}{L{0.52\\columnwidth}L{0.14\\columnwidth}Y}")
s = sub1(s, "\\begin{figure}[!t]\\centering\n\\includegraphics[width=0.94\\textwidth]{images/B/research-design.pdf}",
            "\\begin{figure*}[!t]\\centering\n\\includegraphics[width=0.66\\textwidth]{images/B/research-design.pdf}")
s = star(s, "\\label{fig:research-design}", "figure")
s = sub1(s, "A_{s,d}=(Y_{3A,E,s,d}-Y_{WT,E,s,d})-(Y_{3A,U,s,d}-Y_{WT,U,s,d}).",
            "\\begin{split}A_{s,d}={}&(Y_{3A,E,s,d}-Y_{WT,E,s,d})\\\\&-(Y_{3A,U,s,d}-Y_{WT,U,s,d}).\\end{split}")
s = sub1(s, "A^{X-Y}_{s,d}=(Y_{3A,X,s,d}-Y_{WT,X,s,d})-(Y_{3A,Y,s,d}-Y_{WT,Y,s,d}).",
            "\\begin{split}A^{X-Y}_{s,d}={}&(Y_{3A,X,s,d}-Y_{WT,X,s,d})\\\\&-(Y_{3A,Y,s,d}-Y_{WT,Y,s,d}).\\end{split}")
s = sub1(s, "\\FloatBarrier\n", "")
wr("sections/research-extension.tex", s)
print("built", OUT)
