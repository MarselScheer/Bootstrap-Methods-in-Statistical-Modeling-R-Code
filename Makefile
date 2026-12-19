SHELL := /bin/bash
.ONESHELL:

IMAGE := book_2nd_edition
TAG := 20260617
CONTAINER := book

generate:
	@echo -------------------- $@ $$(date) --------------------
	echo -e "\033[1;33m"
	echo "Generate the results from Chapter $(chapter)."
	echo "Plots will be stored in src/Rplots.pdf."
	echo "Other output will appear here in the terminal."
	echo
	echo "Generation will start in 15 sec."
	echo -e "\033[0m"
	sleep 15
	sudo docker run --rm \
	 -v $(PWD):/rcode \
	 -w /rcode/src \
	 marselscheer/book_2nd_edition:20260617 Rscript chapter_$(chapter).r


