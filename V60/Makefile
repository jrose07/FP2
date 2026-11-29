MODE = None
NAME = v60
all:
ifneq ($(NAME), v60)
	@(find . -type f -name "*" -print0 | xargs -0 sed -i'' -e "s/v60/$(NAME)/g")
	@(mv v60/v60.tex v60/$(NAME).tex)
	@(mv v60 $(NAME))
endif
	$(MAKE) -C $(NAME) MODE=$(MODE)
	cp $(NAME)/build/tex/$(NAME).pdf $(NAME)_rosenbaum_marschang.pdf

plots:
	$(MAKE) -C $(NAME) plot

clean:
	$(MAKE) -C $(NAME) clean

.PHONY: all clean
