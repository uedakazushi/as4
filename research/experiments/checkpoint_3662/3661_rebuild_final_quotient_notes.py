import importlib.util
spec=importlib.util.spec_from_file_location('as4_pdf_build','code/build_pdfs.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);m.DOCUMENTS=('as4_notes_ja_20261024_v1',);m.main()
