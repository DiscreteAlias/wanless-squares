PYTHON ?= python3
PDFLATEX ?= pdflatex
TEX := docs/Wanless-Third.tex
TEXFLAGS := -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build

.PHONY: check replay coverage pdf six six-python standalone intervals interval-law interval-pdfs three-eighths eight-elevenths around-three-eighths paired-transfer component-deficit connected-period connected-small uniform-components remainder-budgets one-below two-below outer shortfall-two variable-shortfall shortfall-three joint-deficiency shortfall-four four-audit shortfall-five shortfall-six shortfall-six-audit five-six-review deficiency-growth shortfall-seven seven-details interval-checks indirect-repair shortfall-seven-audit supplier-loss half-cut cut-audit hole-slope coupled coupled-controls quotient-two quotient-repair packing review-three-fifths eighth-comparisons upper-growth five-eighths component-pairs mixed-pair thirds-comparisons thirds-repair connected-thirds joint-comparisons joint-seven

check:
	$(PYTHON) -B verify.py

replay:
	$(PYTHON) -B verify.py --full
	$(PYTHON) -I -B intervals/three-eighths/model_audit.py
	$(MAKE) component-deficit
	$(MAKE) connected-period
	$(MAKE) uniform-components
	$(MAKE) remainder-budgets
	$(MAKE) component-pairs
	$(MAKE) one-below
	$(MAKE) two-below
	$(MAKE) outer
	$(MAKE) shortfall-two
	$(MAKE) variable-shortfall
	$(MAKE) shortfall-three
	$(MAKE) joint-deficiency
	$(MAKE) four-audit
	$(MAKE) -j3 shortfall-five shortfall-six shortfall-six-audit
	$(MAKE) five-six-review
	$(MAKE) deficiency-growth
	$(MAKE) indirect-repair
	$(MAKE) supplier-loss
	$(MAKE) cut-audit
	$(MAKE) hole-slope
	$(MAKE) packing

packing: coverage
	$(PYTHON) -I -B checks/cut_audit/packing.py

hole-slope: coverage
	$(PYTHON) -I -B intervals/coupled/slope.py

cut-audit: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/cut_audit/exhaust.cpp -o build/cut-audit
	build/cut-audit
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/cut_audit/diagonal.cpp -o build/diagonal-audit
	build/diagonal-audit
	$(PYTHON) -I -B checks/cut_audit/cut_descent_audit.py
	$(PYTHON) -I -B checks/cut_audit/orthogonal.py
	$(PYTHON) -I -B checks/cut_audit/interiors.py
	$(PYTHON) -I -B checks/cut_audit/slope_alt.py
	$(PYTHON) -I -B checks/cut_audit/scalar.py

supplier-loss: coverage
	$(PYTHON) -I -B checks/supplier_loss.py
	$(PYTHON) -I -B checks/concentration.py
	$(PYTHON) -I -B checks/cut_descent.py

indirect-repair: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/indirect_repair.cpp -o build/indirect-repair
	build/indirect-repair

deficiency-growth: coverage
	$(PYTHON) -I -B checks/deficiency_growth.py

five-six-review: coverage
	$(PYTHON) -I -B checks/quarter_audit.py
	$(PYTHON) -I -B checks/small_closure.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/intermediate_graphs.cpp -o build/intermediate-graphs
	build/intermediate-graphs
	$(PYTHON) -I -B checks/check_five_six.py checks

shortfall-six-audit: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/six_enumeration.cpp -o build/six-enumeration
	build/six-enumeration build/six-groups-replay.txt > build/six-candidates.txt
	$(PYTHON) -I -B checks/check_six_enumeration.py build/six-groups-replay.txt build/six-candidates.txt

shortfall-six: coverage
	$(PYTHON) -I -B checks/six_below.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/shortfall_six.cpp -o build/below-six
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/six_detail.cpp -o build/below-six-detail
	build/below-six build/below-six-detail.txt > build/below-six.txt
	cmp checks/six-below.txt build/below-six.txt
	cmp checks/six-below-detail.txt build/below-six-detail.txt
	build/below-six-detail < build/below-six-detail.txt

shortfall-five: coverage
	$(PYTHON) -I -B checks/multi_controls.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/shortfall_five.cpp -o build/shortfall-five
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/five_replay.cpp -o build/five-replay
	build/shortfall-five build/five-profiles.txt > build/five-scores.txt
	cmp checks/five-scores.txt build/five-scores.txt
	build/five-replay build/five-replay.txt
	cmp build/five-profiles.txt build/five-replay.txt

four-audit: shortfall-four
	$(PYTHON) -I -B checks/four_audit/small_cases.py
	$(PYTHON) -I -B checks/four_audit/unsaturated.py
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/four_audit/paired.cpp -o build/audit-paired
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/four_audit/moved.cpp -o build/audit-moved
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/four_audit/tail.cpp -o build/audit-tail
	build/audit-paired > build/audit-paired.txt
	cmp checks/four_audit/paired.txt build/audit-paired.txt
	build/audit-moved > build/audit-moved.txt
	build/audit-tail < build/audit-moved.txt > build/audit-tail.txt
	cmp build/four-profiles.txt build/audit-tail.txt

shortfall-four: coverage
	$(PYTHON) -I -B checks/shortfall_four_graphs.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/shortfall_four.cpp -o build/shortfall-four
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/four_replay.cpp -o build/four-replay
	build/shortfall-four --controls
	build/shortfall-four build/four-profiles.txt > build/four-scores.txt
	build/four-replay build/four-profiles-r.txt > build/four-replay.txt
	cmp build/four-scores.txt build/four-replay.txt
	cmp build/four-profiles.txt build/four-profiles-r.txt

joint-deficiency: coverage
	$(PYTHON) -I -B checks/joint_deficiency.py

shortfall-three: coverage
	$(PYTHON) -I -B checks/shortfall_three_inner.py
	$(PYTHON) -B checks/shortfall_three_graphs.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/shortfall_three.cpp -o build/shortfall-three
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/three_replay.cpp -o build/three-replay
	build/shortfall-three --boundary
	build/shortfall-three > build/three-scores.txt
	build/three-replay > build/three-replay.txt
	cmp build/three-scores.txt build/three-replay.txt

variable-shortfall: coverage
	$(PYTHON) -I -B checks/twenty_eight.py
	$(PYTHON) -I -B checks/twenty_two.py
	$(PYTHON) -I -B checks/rectangle_controls.py

shortfall-two: coverage
	$(PYTHON) -I -B checks/shortfall_graphs.py
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/shortfall_two.cpp -o build/shortfall-two
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/shortfall_replay.cpp -o build/shortfall-replay
	build/shortfall-two --scores > build/shortfall-scores.txt
	build/shortfall-replay > build/shortfall-replay.txt
	cmp build/shortfall-scores.txt build/shortfall-replay.txt

outer: coverage
	$(PYTHON) -I -B checks/outer.py

two-below: coverage
	$(PYTHON) -I -B checks/two_below.py

one-below: coverage
	$(PYTHON) -I -B checks/one_below.py

component-pairs: coverage
	$(PYTHON) -I -B checks/component_pairs.py
	$(PYTHON) -I -B checks/component_triangle.py

remainder-budgets: coverage
	$(PYTHON) -I -B checks/remainder_budgets.py

uniform-components: coverage
	$(PYTHON) -I -B checks/uniform_components.py

connected-period: coverage
	$(PYTHON) -I -B checks/connected_period.py

connected-small: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra checks/connected_small.cpp -o build/connected-small
	build/connected-small

component-deficit: coverage
	$(PYTHON) -I -B checks/component_deficit.py

coverage:
	$(PYTHON) -B verify.py --coverage

pdf:
	mkdir -p build
	$(PDFLATEX) $(TEXFLAGS) $(TEX)
	$(PDFLATEX) $(TEXFLAGS) $(TEX)

six: coverage
	$(PYTHON) -I -B degree-six/verify.py
	$(PYTHON) -B verify.py --coverage

six-python: coverage
	$(PYTHON) -I -B degree-six/verify.py --python-only

standalone:
	mkdir -p build
	$(PYTHON) -I -B degree-six/standalone.py > build/WanlessSix.lean
	cd degree-six && lean -j 2 -t 0 -DwarningAsError=true ../build/WanlessSix.lean

intervals: coverage
	$(MAKE) -j2 interval-checks shortfall-seven

shortfall-seven-audit: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG -DENUMERATE_SEVEN checks/six_enumeration.cpp -o build/seven-enumeration
	$(PYTHON) -I -B checks/check_seven_enumeration.py

shortfall-seven: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/shortfall_seven.cpp -o build/below-seven
	$(PYTHON) -I -B checks/seven_schedule.py
	$(MAKE) seven-details

seven-details: coverage
	$(PYTHON) -I -B checks/seven_schedule.py --assemble
	$(CXX) -std=c++20 -O3 -Wall -Wextra -UNDEBUG checks/seven_detail.cpp -o build/seven-detail
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/mixed_controls.cpp -o build/mixed-controls
	build/mixed-controls
	build/seven-detail < build/seven-below-detail.txt
	$(PYTHON) -I -B checks/seven_walks.py build/seven-below-detail.txt

interval-checks: coverage
	$(PYTHON) -I -B intervals/replay.py
	$(MAKE) three-eighths
	$(MAKE) eight-elevenths
	$(MAKE) around-three-eighths
	$(MAKE) paired-transfer
	$(MAKE) half-cut
	$(MAKE) coupled
	$(MAKE) coupled-controls
	$(MAKE) quotient-two
	$(MAKE) review-three-fifths
	$(MAKE) five-eighths
	$(MAKE) connected-thirds
	$(MAKE) joint-seven
	$(MAKE) mixed-pair
	$(MAKE) connected-small
	$(PYTHON) -B verify.py --coverage

joint-seven: joint-comparisons
	$(PYTHON) -I -B checks/joint_seven_tenths.py
	$(PYTHON) -I -B intervals/joint-seven/cut.py
	$(PYTHON) -I -B intervals/joint-seven/endpoint.py
	$(PYTHON) -I -B intervals/joint-seven/switches.py

joint-comparisons: coverage
	$(PYTHON) -I -B intervals/joint-seven/prefix.py
	$(PYTHON) -I -B intervals/joint-seven/expand.py
	$(PYTHON) -I -B intervals/joint-seven/interpolate.py
	$(PYTHON) -I -B intervals/joint-seven/newton.py
	$(PYTHON) -I -B intervals/joint-seven/negative.py

connected-thirds: thirds-comparisons thirds-repair
	$(PYTHON) -I -B intervals/connected-thirds/cut.py
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/thirds_endpoint.cpp -o build/thirds-endpoint
	build/thirds-endpoint

thirds-repair: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/thirds_repair.cpp -o build/thirds-repair
	build/thirds-repair

thirds-comparisons: coverage
	$(PYTHON) -I -B intervals/connected-thirds/expand.py
	$(PYTHON) -I -B intervals/connected-thirds/interpolate.py
	$(PYTHON) -I -B intervals/connected-thirds/newton.py
	$(PYTHON) -I -B intervals/connected-thirds/negative.py

mixed-pair: coverage
	$(PYTHON) -I -B checks/mixed_pair.py
	$(PYTHON) -I -B intervals/five-eighths/expand.py mixed
	$(PYTHON) -I -B intervals/five-eighths/interpolate.py mixed
	$(PYTHON) -I -B checks/cut_audit/newton.py mixed

five-eighths: eighth-comparisons upper-growth
	$(PYTHON) -I -B intervals/five-eighths/cut.py

upper-growth: coverage
	$(PYTHON) -I -B intervals/five-eighths/growth.py

eighth-comparisons: coverage
	$(PYTHON) -I -B intervals/five-eighths/expand.py
	$(PYTHON) -I -B intervals/five-eighths/interpolate.py
	$(PYTHON) -I -B checks/cut_audit/newton.py
	$(PYTHON) -I -B intervals/five-eighths/negative.py

review-three-fifths: coverage
	$(PYTHON) -I -B checks/cut_audit/homogeneous.py
	$(PYTHON) -I -B checks/cut_audit/sampling.py

quotient-repair: coverage
	$(PYTHON) -I -B intervals/quotient-two/repair.py

quotient-two: coverage quotient-repair
	$(PYTHON) -I -B intervals/quotient-two/charges.py
	$(PYTHON) -I -B intervals/quotient-two/expand.py
	$(PYTHON) -I -B intervals/quotient-two/interpolate.py
	$(PYTHON) -I -B intervals/quotient-two/negative.py

coupled-controls: coverage
	mkdir -p build
	$(CXX) -std=c++17 -O3 -Wall -Wextra -UNDEBUG checks/cut_audit/changes.cpp -o build/changes
	build/changes
	$(PYTHON) -I -B intervals/coupled/negative.py

coupled: coverage
	$(PYTHON) -I -B intervals/coupled/charges.py
	$(PYTHON) -I -B intervals/coupled/prove.py
	$(PYTHON) -I -B intervals/coupled/interpolate.py

three-eighths: coverage
	$(PYTHON) -I -B intervals/three-eighths/reconstruct.py
	$(PYTHON) -I -B intervals/three-eighths/point.py
	$(PYTHON) -I -B intervals/three-eighths/pointrow.py
	$(PYTHON) -I -B intervals/three-eighths/bounds.py
	$(PYTHON) -I -B intervals/three-eighths/checkrows.py
	$(PYTHON) -I -B intervals/three-eighths/terminal.py
	$(PYTHON) -I -B intervals/three-eighths/terminalrows.py
	$(PYTHON) -I -B intervals/three-eighths/scalars.py

eight-elevenths: coverage
	$(PYTHON) -I -B intervals/eight-elevenths/certify.py
	$(PYTHON) -I -B intervals/eight-elevenths/rowcheck.py
	$(PYTHON) -I -B intervals/eight-elevenths/scalars.py

around-three-eighths: coverage
	$(PYTHON) -I -B intervals/around-three-eighths/bernstein.py
	$(PYTHON) -I -B intervals/around-three-eighths/rowproof.py
	$(PYTHON) -I -B intervals/around-three-eighths/scalars.py
	$(PYTHON) -I -B intervals/around-three-eighths/examples.py

half-cut: coverage
	$(PYTHON) -I -B intervals/half-cut/removal.py
	$(PYTHON) -I -B intervals/half-cut/verify.py
	$(PYTHON) -I -B intervals/half-cut/replay.py

paired-transfer: coverage
	$(PYTHON) -I -B intervals/paired-transfer/columns.py
	$(PYTHON) -I -B intervals/paired-transfer/rows.py
	$(PYTHON) -I -B intervals/paired-transfer/scalars.py

interval-law: coverage
	$(PYTHON) -I -B intervals/replay.py --law
	$(PYTHON) -B verify.py --coverage

INTERVAL_PAPERS := Wanless-Seven Wanless-Uniform Wanless-Five-Sevenths

interval-pdfs:
	mkdir -p build
	set -e; for paper in $(INTERVAL_PAPERS); do \
		$(PDFLATEX) $(TEXFLAGS) "docs/$$paper.tex"; \
		$(PDFLATEX) $(TEXFLAGS) "docs/$$paper.tex"; \
	done
