.PHONY: check basis replication
check:
	sha256sum --quiet -c SHA256SUMS
	cd 01_basis_enumeration && python3 check.py && python3 constructions.py
	python3 02_genbg_check/verify.py
	python3 03_labeled_clutters/check_saved.py
	python3 04_basis_replication/arithmetic.py
basis:
	sh 01_basis_enumeration/reproduce.sh both
replication:
	bash 04_basis_replication/reproduce.sh
