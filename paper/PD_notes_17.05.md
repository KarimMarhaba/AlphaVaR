- The technical language appropriate for an application note is good. However, we have to make sure the work does not read as a technical summary and still motivates readers. 
- You propose many questions that AlphaVaR can address (and it can!) but we fail to show them one by one in the text. This creates a gap. 
- The figure needs revision. Most panels are either too crowded or not readable. Furthermore, there are not called in the manuscript.
- You can also create a nice figure from the Shiney App and explain it. For example: In the variant tab, users can do this and that ...
- The scoring formulas we used should be written as Equations so people can read them better and also criticize. 
- Variables such as n_track should never be written this way in the text. Use proper formatting with suscript and superscript when necessary.
- We need a supplementary information as well. Perhaps, the PDF report of this variable would be good.
- You do not talk about the app at all. Have you decided to not present it as an app? I suggest you keep it even if some functions are still preliminary. 
- You are not walking your readers through the text. I know it can be annoying to make everything connected and well-explained but you are writing a paper and your readers have only this text to know your work. So, it's best to make it super accessible and explained. After all, we are writing this paper for other peoples not for us :slightly_smiling_face:
- Also, you have to present the difficulty of interpreting AlphaGenome result first and then offer your work to make sense of it. You can do this by showing part of the result AlphaGenome generates in your figure 1, 
- The text is short but it could well be the format that Application Note demands. Please print the word count in the next version and indicate if we are above or below the limit.
- Author list: Karim Marhaba*, Carlo Maj, Johannes Schumacher, Poruia Dasmeh* (*Corresponding authos: Karim Marhaba, and Porua Dasmeh)
- Affiliation: Center for Human Genetics, Philipps University of Marburg, Marburg, Germany



Zum ersten Satz vom Abstract: 
- (PD: the beginning of the abstract is blunt. It’s better to use a softer language) Google DeepMind’s AlphaGenome (Avsec et al., 2026) predicts variant effects across diverse genomic modalities at single-base-pair resolution within a one-megabase sequence context, generating tens of thousands of track-level outputs per variant. However, interpreting which modalities, tissues, and genomic tracks are most informative remains challenging. Here, we present AlphaVaR, an R package for structured analysis and interpretation of AlphaGenome variant-effect predictions. …..

Zum letzten Abschnitt der Introduction:
- Here, we present AlphaVaR, …


It is designed to help address several central questions that arise when interpreting large-scale variant-effect predictions: Which tissues are most affected? Which genomic modalities drive the signal? Which gene is the most likely causal target? How tissue-specific is the predicted effect? Conversely, when evaluating multiple candidate variants, AlphaVaR enables prioritization of the variants most likely to be causal.
- AlphaVaR has the potential to address these questions as you showed clearly. However, this text fails to show these and that creates an issue: the curse of knowledge! You know alraedy what AlphaVaR does bit the editor and the reviewers know nothing. So either we should not bring these question up-front or
we should adress them clearly.

Kommentar zu Zeile 116 (Causal evidence pipeline):
- Please use the scoring formulas as equation so people can better understand and think about them. They should not be written within the text. Also, unless you introduce a function (e.g., av_summary_regulatoy_impact), the other variables should be written with the equation and correct formatting (e.g., n_sig_tracks ot n_tracks). Use sub- and superscript when necessary.

Kommentar zu Zeile 133 (Interfaces):
- Motivate the readers by starting the paragraph for the reason you do a task: 

To visualize …..
To calculate ….

Kommentar zum Abschnitt "Application: the BCL11A erythroid enhancer: variant in the gene XXX, that encodes YYY"

Kommentare zu den Figures: 
- refer correctly to genes, cells, etc. For example, "tracks in K52" should be "tracks in K52 cells"
- We habe to revise the figures and make sure the panels are cited or called in the text. Also, the text should follow the order. For example: the global modality enrichment flags rs1427407 as a strong chromatins.accesibility variant (Figure 2A),...
- You are not walking your readers thorugh the steps. First, you mention that the enrichment shows chromatin accesibility. But then you jump into K562 without mentioning how you got there. Then you go to read the scores for VATA1, TAL1, ... which are not only shown in the figure, but also seem like you are just reading from AphaGenome's predictions.