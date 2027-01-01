# How much does age change the sensory nerve comparison?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Clinical measurements  ·  Nerve conduction

The public workbook from [Ni et al.](https://doi.org/10.1371/journal.pone.0122279) makes it possible to reproduce the sensory nerve comparison and ask what happens if we account for age. Among 87 men with nerve data, the recorded duration equals age at diagnosis minus age at first weakness in every row.

Comparing more than 49 with 49 or fewer CAG repeats, the higher-repeat group was about 11 years younger at diagnosis at a given duration. These right-sided response differences in microvolts shrink when diagnosis age enters the model.

| Sensory nerve | Adjust for duration | Also adjust for diagnosis age |
|---|---:|---:|
| Median, 84 measurements | +6.10 | +3.16 |
| Ulnar, 82 | +2.90 | +1.82 |
| Sural, 84 | +4.21 | +2.64 |

All three adjusted intervals include zero. The prediction that at least two differences would shrink by half failed. Neither model settles whether repeat length influences sensory neurons.

**What would improve the interpretation?** A description of when nerve testing occurred relative to genetic diagnosis. The direction and size of any timing gap would tell reusers whether diagnosis age is a useful proxy. No individual records are needed.

[Reanalysis and uncertainty](../../20261227T035437Z/nerve/README.md) · [Published Tables 4 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374859/)

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
