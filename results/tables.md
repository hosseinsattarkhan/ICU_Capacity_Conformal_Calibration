## Synthetic regime map

| Cap | Regions | N | vs SAA twin (%) | vs best non-DRO (%) |
|------------------------|---------------------------------|------------------------|------------------------|---------------------------|
| 0.5% | identical | 10 | -6.4 | +0.6 |
| 0.5% | identical | 20 | -2.6 | +0.5 |
| 0.5% | identical | 45 | -0.8 | +0.3 |
| 0.5% | identical | 90 | -0.2 | +0.1 |
| 0.5% | mixed | 10 | -5.5 | -0.2 |
| 0.5% | mixed | 20 | -3.4 | -3.4 |
| 0.5% | mixed | 45 | -0.8 | -0.8 |
| 0.5% | mixed | 90 | -0.5 | -0.5 |
| 3% | identical | 10 | -2.4 | +2.2 |
| 3% | identical | 20 | -2.6 | +0.9 |
| 3% | identical | 45 | -2.1 | +0.5 |
| 3% | identical | 90 | -0.4 | +0.4 |
| 3% | mixed | 10 | -5.8 | +1.5 |
| 3% | mixed | 20 | -1.3 | -0.1 |
| 3% | mixed | 45 | -0.8 | -0.8 |
| 3% | mixed | 90 | -0.3 | -0.3 |

## Confirmation

| N | Best non-DRO | Beds | Best DRO | Beds | Difference % (s.e.) |
|------------------------|---------------------------------------------------------|------------------------|------------------------------------|------------------------|------------------------------------|
| 10 | common quantile | 919.3 | DRO pooled | 918.6 | -0.01 (0.16) |
| 20 | SAA+buffer regional | 866.2 | DRO regional | 868.4 | +0.27 (0.24) |
| 45 | SAA+buffer regional | 827.4 | DRO regional | 828.0 | +0.04 (0.20) |

## United States

| Rule | Beds needed | vs best non-DRO (%) | 95% interval (beds) | Static CRC unmet (%) | CRC beds |
|------------------------------------------------------------------|------------------------|---------------------------|------------------------------|------------------------|------------------------|
| Proportional | 942 | +0.0 | 0 to 0 | 0.44 | 1513 |
| SAA + buffer, pooled | 947 | +0.6 | 1 to 12 | 0.44 | 1519 |
| Pooled quantile | 961 | +2.1 | 10 to 24 | 0.43 | 1536 |
| SAA, pooled | 983 | +4.4 | 17 to 57 | 0.43 | 1558 |
| DRO, pooled | 997 | +5.9 | 19 to 81 | 0.43 | 1575 |
| SAA + buffer, regional | 1022 | +8.5 | 10 to 152 | 0.44 | 1629 |
| DRO, regional | 1053 | +11.9 | 59 to 173 | 0.42 | 1669 |
| SAA, regional | 1061 | +12.6 | 62 to 190 | 0.42 | 1696 |

## Italy

| Rule | Beds needed | vs best non-DRO (%) | Static CRC unmet (%) | Adaptive unmet (%) |
|------------------------------------------------------------------|------------------------|---------------------------|------------------------|------------------------------|
| Pooled quantile | 73.4 | +0.0 | 4.40 | 3.62 |
| SAA + buffer, pooled | 73.4 | +0.0 | 4.40 | 3.62 |
| SAA, pooled | 73.8 | +0.6 | 4.39 | 3.61 |
| DRO, pooled | 74.0 | +0.9 | 4.38 | 3.61 |
| SAA + buffer, regional | 75.0 | +2.2 | 4.35 | 3.56 |
| DRO, regional | 77.8 | +6.0 | 4.28 | 3.55 |
| SAA, regional | 78.1 | +6.4 | 4.27 | 3.55 |
| Proportional | 78.8 | +7.4 | 4.22 | 3.52 |

## Influenza

| Rule | Capacity needed | vs best non-DRO (%) | Static CRC unmet (%) | Adaptive unmet (%) |
|------------------------------------------------------------------|------------------------------|---------------------------|------------------------|------------------------------|
| SAA + buffer, pooled | 1727 | +0.0 | 6.91 | 6.07 |
| Pooled quantile | 1747 | +1.1 | 6.93 | 6.09 |
| SAA, pooled | 1751 | +1.4 | 6.92 | 6.08 |
| DRO, pooled | 1756 | +1.7 | 6.91 | 6.08 |
| Proportional | 1771 | +2.5 | 6.73 | 5.99 |
| SAA + buffer, regional | 1787 | +3.5 | 6.89 | 6.06 |
| DRO, regional | 1851 | +7.2 | 7.01 | 6.08 |
| SAA, regional | 1856 | +7.5 | 7.02 | 6.08 |

## Sensitivity

| Data | Setting | Best non-DRO | Capacity | Best DRO | Difference (%) | 95% interval (%) | Validation-selected (%) |
|---------------------------------------|------------------------------------------|------------------------------------------------------------|------------------------------|------------------------|------------------------------------|---------------------------------------------|---------------------------------------------------------------|
| Influenza | base | SAA + buffer, pooled | 1727 | 1756 | +1.7 | +0.0 to +3.1 | +1.69 |
| Italy | base | Pooled quantile | 73.5 | 74.1 | +0.8 | +0.1 to +3.0 | +0.48 |
| Italy | cap 0% | SAA, pooled | 76.4 | 76.6 | +0.4 | -0.0 to +0.9 | +0.31 |
| Italy | cap 2% | Pooled quantile | 68.3 | 68.8 | +0.7 | -0.1 to +5.8 | +0.11 |
| Italy | b=3 | Pooled quantile | 73.5 | 73.9 | +0.6 | +0.1 to +2.4 | +0.32 |
| Italy | b=10 | Pooled quantile | 73.5 | 74.2 | +1.0 | +0.2 to +3.3 | +0.61 |
| Italy | c=0.25 | Pooled quantile | 73.5 | 74.2 | +0.9 | +0.2 to +3.1 | +0.52 |
| Italy | c=3 | Pooled quantile | 73.5 | 73.9 | +0.5 | -0.0 to +1.9 | +0.38 |
| Italy | regional costs | Cost-aware quantile | 65.8 | 66.6 | +1.1 | -0.2 to +3.2 | -1.92 |
| United States | base | Proportional | 674 | 714 | +6.0 | +0.2 to +9.8 | +5.15 |
| United States | cap 0% | Proportional | 895 | 943 | +5.4 | +1.6 to +8.6 | +5.38 |
| United States | cap 2% | SAA + buffer, pooled | 575 | 596 | +3.7 | not informative | -0.07 |
| United States | b=3 | Proportional | 674 | 709 | +5.3 | +0.2 to +8.8 | +4.44 |
| United States | b=10 | Proportional | 674 | 720 | +6.9 | +0.5 to +10.8 | +6.05 |
| United States | c=0.25 | Proportional | 674 | 716 | +6.3 | +0.4 to +10.5 | +5.46 |
| United States | c=3 | Proportional | 674 | 703 | +4.4 | -0.6 to +7.4 | +4.37 |

## Validation-selected comparisons

| Data | Non-DRO rule chosen | Test need | DRO rule chosen | Test need | Difference (%) |
|---------------------------------------|------------------------------------------------------------------|------------------------|---------------------------------|------------------------|------------------------------------|
| United States | SAA + buffer, regional | 1022.0 | DRO, pooled | 996.9 | -2.45 |
| Italy | SAA + buffer, pooled | 73.4 | DRO, pooled | 74.0 | +0.85 |
| Influenza | SAA + buffer, pooled | 1727.0 | DRO, pooled | 1756.2 | +1.69 |

