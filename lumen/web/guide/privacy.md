# Where your data stay

Your files are read and analyzed by your own browser, on your own device. Lumen has no upload, no account and no server that computes. Nobody else receives your data.

![What moves and what does not. Lumen and its examples come to your device. Your files go only from your disk into the page.](img/privacy.webp)

## What happens when you open a file

1. The browser reads the file from your disk into the memory of the page.
2. The analysis runs in that page, as compiled code and on your graphics card.
3. Figures, tables and scripts are saved straight to your downloads.
4. When you close the page, the data are gone from it. Nothing is stored in between.

## What does use the network

| When | What is requested | What others can learn |
|---|---|---|
| You open the site | The program, and later its gene lists | That you visited, as with any website |
| You open an example | The example data | Which example you opened |
| You use Novae | Parts of the model, from huggingface.co | Which of your genes the model knows. No counts and no positions. Lumen asks first. |

Lumen sets no cookies and has no tracking. It remembers two things on your device: that you read the notice, and whether you like a dark background. Your browser also keeps a copy of the program, so that Lumen opens without a network.

## Check it yourself

Open the site, wait a few seconds, switch off your network, and then open your file. In browsers that let a site keep a copy of itself, which is most of them, everything still works except the examples and Novae. You can also watch the network tab in the tools of your browser.

We made this check as well. We opened a file with 8,186 cells, ran nine steps and recorded every request of the page. There were no requests to other servers, and none that carried data. With the server switched off after the page had loaded, the same file opened and seven steps ran.

## Without the website

The Python package and a local copy of the site do the same work with no website at all. Use them if your rules do not allow web tools.

## Take care

This covers Lumen, not your whole computer. Browser extensions can read pages, and a file in a synced folder is already in a cloud. Follow the rules for your data.
