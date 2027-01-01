# Neighborhoods

**Which cell groups touch more than chance?** Lumen counts the links between every pair of groups. Then it shuffles the group labels many times, keeps the cells in place, and counts again. The z score is the distance between the real count and the shuffled ones.

![The settings in the Analysis panel](img/f-near-0.webp)
![Neighborhoods in a breast tumor. Red pairs touch more than after shuffling, blue pairs less.](img/f-near-1.webp)

## How it works

![Where a z score comes from. Gray: links between T cells and macrophages after each of 1,000 shuffles. Line: the real number.](img/f-near-idea.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Permutations | 500 | How often the labels are shuffled. 500 is enough to look around, 5,000 for a publication. |

## How to read it

- The diagonal is usually red, because cells of one type sit together.
- Look for red squares off the diagonal. They mark types that mix.

## Take care

Large tissues give large z scores. Compare pairs within one dataset, not values between datasets. Shuffling ignores tissue structure, so two types in the same compartment look attracted.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
