# Domains from a foundation model

**What does a model trained on many tissues see?** Novae is a graph neural network trained on about 30 million cells. It turns each cell and its surroundings into 64 numbers. Lumen divides those into domains. The model runs on your device and is not trained further.

![The settings in the Analysis panel](img/f-novae-0.webp)
![Seven Novae domains in the lymph node.](img/f-novae-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Model | from your data | The model that fits your species or tissue. |
| Number of domains | 7 | How many domains to form. |
| Divide by | Clusters in these data | Divide these cells by similarity, or use the types that Novae learned. |
| Copy | From huggingface.co | Where the model comes from. Lumen asks before it reads it from huggingface.co. |
| Micrometers per unit | 1 | Micrometers in one unit of your coordinates. |

## How to read it

- The step prints how many of your genes the model knows. The more, the better.
- “The model’s own types” uses names that stay the same between samples, so it suits comparisons.

## Take care

Large datasets take minutes. The model expects distances in micrometres. If your coordinates use another unit, set the factor. When the model is read from huggingface.co, your counts stay on the device, but the requests can show which genes you measured. Lumen asks before it does this.

## Source

Blampey et al. 2025, Nature Methods.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
