.PHONY: clean run plabel test-plabel ms2cos-stats

run:
	python3 main.py

plabel:
	python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini

ms2cos-stats:
	python3 -m p_label_efficiency.ms2cos_stats --configpath p_label_efficiency/config.ini

test-plabel:
	python3 -m pytest p_label_efficiency/tests/ -v

clean:
	rm -f checkpoint.pkl
	rm -f SILAC_mix.csv
	rm -f p_label_efficiency.csv
	rm -f p_label_efficiency.csv.summary.txt
	rm -f *.cache
	rm -f *fake.mgf

