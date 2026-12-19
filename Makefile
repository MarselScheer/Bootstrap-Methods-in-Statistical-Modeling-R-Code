SHELL := /bin/bash
.ONESHELL:

IMAGE := book_2nd_edition
TAG := 20260617
CONTAINER := book

define ask_confirm
    @read -p "Do you want to continue? [y/N] " answer
    if [ "$$answer" = "y" ]; then
        echo "Continuing..."
    else
        echo "Aborted!"
        exit 1
    fi
endef

generate:
	@echo -------------------- $@ $$(date) --------------------
	echo -e "\033[1;33m"
	echo "Executing the code will require docker to be installed and will pull the docker image"
	echo
	echo "     marselscheer/book_2nd_edition:20260617"
	echo
	echo "to execute the code for Chapter $(chapter)."
	echo -e "\033[0m"
	$(ask_confirm)
	docker run --rm \
	 -v $(PWD):/rcode \
	 -w /rcode/src \
	 marselscheer/book_2nd_edition:20260617 Rscript chapter_$(chapter).r

