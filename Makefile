.PHONY: clean run plabel test-plabel

run:
	python3 main.py

plabel:
	python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini

test-plabel:
	python3 -m pytest p_label_efficiency/tests/ -v

clean:
	rm -f checkpoint.pkl
	rm -f c13_mix.csv
	rm -f *.cache
	rm -f *fake.mgf


