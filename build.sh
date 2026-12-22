#!/bin/sh
# Builds paper/letter.pdf and paper/supplement.pdf, and with "./build.sh review" also one PDF with both, in large type with line numbers.
set -e
cd "$(dirname "$0")/paper"
tex() { latexmk -g -pdf -interaction=nonstopmode -halt-on-error "$1" >/dev/null 2>&1 || { grep -n "^!" "${1%.tex}.log"; exit 1; }; }
tex letter.tex
tex supplement.tex
if [ "$1" = "review" ]; then
  mkdir -p ../review
  OPT='aps,prl,onecolumn,notitlepage,nofootinbib,floatfix,superscriptaddress,linenumbers,12pt'
  # Letter: one column, large type, line numbers
  sed -e "s/^\\\\documentclass\[[^]]*\]/\\\\documentclass[$OPT]/" -e 's/width=0.96\\columnwidth/width=0.62\\columnwidth/' \
      -e 's/^\\begin{document}/\\renewcommand{\\baselinestretch}{1.45}\\begin{document}/' -e '/^\\twocolumngrid/d' -e '/^\\onecolumngrid/d' letter.tex > review_letter.tex
  tex review_letter.tex
  NEXT=$(($(pdfinfo review_letter.pdf | awk '/^Pages/{print $2}') + 1))
  # supplement: the pages go on, and its line numbers begin with S
  sed -e "s/^\\\\documentclass\[[^]]*\]/\\\\documentclass[$OPT]/" -e 's/{\\baselinestretch}{[^}]*}/{\\baselinestretch}{1.45}/' -e 's/{letter}\[nocite\]/{review_letter}[nocite]/' \
      -e "s/^\\\\begin{document}/\\\\begin{document}\\\\setcounter{page}{$NEXT}\\\\renewcommand{\\\\thelinenumber}{S\\\\arabic{linenumber}}/" supplement.tex > review_supplement.tex
  tex review_supplement.tex
  pdfunite review_letter.pdf review_supplement.pdf ../review/review.pdf
  rm -f review_letter.* review_supplement.* review_letterNotes.bib review_supplementNotes.bib
fi
