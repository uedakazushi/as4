# Existing TeX inputs are relative to the repository root.
# Run from that root; the VS Code recipe sets cwd explicitly.
@default_files = ('papers/as4.tex');
$do_cd = 0;
$pdf_mode = 4;
$lualatex = 'lualatex -synctex=1 -interaction=nonstopmode -halt-on-error -file-line-error %O %S';
$bibtex_use = 2;
$out_dir = 'build';
