# Results: what a GenomeLens run produces

Every file here is GenomeLens v2.0 output for a **made-up person**, not a real one: the test chip file
`data/test_genome.txt`, the matching sequencing file in `tests/fixtures/synthetic/matched_wgs/` and the labs in
`data/test_labs.json` (a 30-year-old with poor labs and a BMI of 35). Nothing here is medical advice. As in every
public report, each drug result points to the CPIC guideline instead of giving dosing advice.

| File | What it shows |
|---|---|
| [Synthetic chip report.pdf](Synthetic%20chip%20report.pdf) | The summary report from the consumer chip file |
| [Synthetic sequencing report.pdf](Synthetic%20sequencing%20report.pdf) | The same person's summary report from a sequencing file |
| [Chip vs sequencing and pediatric demo.pdf](Chip%20vs%20sequencing%20and%20pediatric%20demo.pdf) | What changes between the two kinds of input, and the randomized pediatric and family-planning demonstration |
| [Synthetic biological age page.pdf](Synthetic%20biological%20age%20page.pdf) | The lab page: biological age and how each lab compares |

![The report, with the contents down the left side](images/Report%20with%20sidebar.png)

![The same person as a chip file and as a sequencing file](images/Chip%20vs%20sequencing.png)

![The randomized pediatric and family-planning demonstration](images/Pediatric%20demo.png)

![The lab page: biological age](images/Biological%20age.png)

## Make these yourself

```bash
GENOMELENS_INPUT_PROVENANCE=synthetic python analyze.py data/test_genome.txt --bloodwork data/test_labs.json --height-cm 178 --weight-kg 111 --no-ai --report-mode summary --pdf --output out/report.html
python -m tools.demo.peds_family_demo --seed 42 --markdown
```

Every GitHub test run shows the same comparison and demonstration on its Summary page.
