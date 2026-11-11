<div class="nb-md-page-hook" aria-hidden="true"></div>

# Quartet comparisons

A quartet is a set of four tips. Two trees may resolve it in the same way, resolve it differently, or leave it unresolved. Quartet comparisons distinguish disagreement from missing resolution.


```python
import toytree
import pandas as pd
```


```python
# These trees share one internal split and differ in the other.
first = toytree.tree("(((a:1,b:1):1,c:1):1,(d:1,e:1):1);")
second = toytree.tree("(((a:1,c:1):1,b:1):1,(d:1,e:1):1);")

# Draw the two inputs before comparing their relationships.
toytree.mtree([first, second]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, label=["First", "Second"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="tb8ce47897d8d4f9997386ea707ef5468" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t08f1e7c5406f4032892276668239b2ab"><g class="toyplot-coordinates-Cartesian" id="t1e576876dca84f1d903db6f30cdf2947"><clipPath id="t22f6bd3530bb4669a0ccedd050a2ceac"><rect x="20.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#t22f6bd3530bb4669a0ccedd050a2ceac)"><g class="toytree-mark-Toytree" id="tb13f6a8c1bbf4a20844d95b1333213ba"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 185.2 218.7 L 185.2 241.7 L 262.3 241.7" id="5,0" style=""></path><path d="M 185.2 218.7 L 185.2 195.8 L 262.3 195.8" id="5,1" style=""></path><path d="M 108.1 184.4 L 108.1 150.0 L 262.3 150.0" id="6,2" style=""></path><path d="M 185.2 81.3 L 185.2 104.2 L 262.3 104.2" id="7,3" style=""></path><path d="M 185.2 81.3 L 185.2 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 108.1 184.4 L 108.1 218.7 L 185.2 218.7" id="6,5" style=""></path><path d="M 31.0 132.8 L 31.0 184.4 L 108.1 184.4" id="8,6" style=""></path><path d="M 31.0 132.8 L 31.0 81.3 L 185.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-15.169000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">First</text></g></g><g class="toyplot-coordinates-Cartesian" id="tfb4cac9b64bc490abdd248bbaff033ee"><clipPath id="tf48151b852cc4f279b5004b8746ab617"><rect x="310.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#tf48151b852cc4f279b5004b8746ab617)"><g class="toytree-mark-Toytree" id="t892feee6fbf445f3ac6110b0b488f77b"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 475.2 218.7 L 475.2 241.7 L 552.3 241.7" id="5,0" style=""></path><path d="M 475.2 218.7 L 475.2 195.8 L 552.3 195.8" id="5,1" style=""></path><path d="M 398.1 184.4 L 398.1 150.0 L 552.3 150.0" id="6,2" style=""></path><path d="M 475.2 81.3 L 475.2 104.2 L 552.3 104.2" id="7,3" style=""></path><path d="M 475.2 81.3 L 475.2 58.3 L 552.3 58.3" id="7,4" style=""></path><path d="M 398.1 184.4 L 398.1 218.7 L 475.2 218.7" id="6,5" style=""></path><path d="M 321.0 132.8 L 321.0 184.4 L 398.1 184.4" id="8,6" style=""></path><path d="M 321.0 132.8 L 321.0 81.3 L 475.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-25.284000000000002" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Second</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## get_treedist_quartets

The method returns one Series containing both counts and derived scores. Begin with the counts.


```python
# Compare the five possible four-tip sets among these five tips.
comparison = first.distance.get_treedist_quartets(second)
```


```python
# Show the counts from the returned Series.
comparison[["Q", "S", "D", "U", "R1", "R2", "N"]]
```




    Q     5.0
    S     3.0
    D     2.0
    U     0.0
    R1    0.0
    R2    0.0
    N     5.0
    dtype: float64



Three quartets agree and two conflict. No quartet is unresolved.

| Count | Meaning |
|---|---|
| `Q` | Number of four-tip sets, n choose 4 |
| `S` | Resolved the same way in both trees |
| `D` | Resolved differently in both |
| `U` | Unresolved in both |
| `R1` | Resolved only in the first tree |
| `R2` | Resolved only in the second tree |
| `N` | `S + D + U + R1 + R2`, equal to `Q` |

Swapping inputs exchanges `R1` and `R2`; counts are not changed into similarities by the `similarity` argument.

## Read a score

Steel–Penny dissimilarity counts quartets that conflict or are resolved in only one tree. Its similarity also credits quartets unresolved in both.


```python
# Request similarity scores for the same pair of trees.
similarity = first.distance.get_treedist_quartets(second, similarity=True)
```


```python
# Display selected scores by name from the returned Series.
pd.Series({
    "Steel–Penny dissimilarity": comparison["steel_and_penny"],
    "Steel–Penny similarity": similarity["steel_and_penny"],
    "Symmetric divergence": comparison["symmetric_divergence"],
})
```




    Steel–Penny dissimilarity    0.4
    Steel–Penny similarity       0.6
    Symmetric divergence         0.8
    dtype: float64



## get_treedist_quartet

Request a single scalar score by name. The default is `symmetric_difference`; this call uses the same quartet counts and formulas as the Series interface.


```python
# Compute one named dissimilarity as a scalar.
steel_penny = first.distance.get_treedist_quartet(
    second, metric="steel_and_penny",
)

# Inspect the scalar result.
steel_penny
```




    0.4



Two of five quartets disagree, giving dissimilarity 0.4 and similarity 0.6. Symmetric divergence is 0.8 because it counts each conflicting resolution twice. Its range is 0–2, and the complementary similarity can be negative; do not interpret it as a probability.

## Unresolved relationships

Compare a resolved tree with a star tree. All five quartets are now resolved only in the first input.


```python
# Show the loss of resolution before measuring it.
star = toytree.tree("(a,b,c,d,e);")
toytree.mtree([first, star]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14}, label=["Resolved", "Star"],
    use_edge_lengths=False,
);
```


<div class="toyplot" id="td2a782bed6d04f7ebb0619202d882248" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t6fda113ab04c47ab82e2b398a60738ad"><g class="toyplot-coordinates-Cartesian" id="t237bd7e779ba401d90fe744b82256436"><clipPath id="t11f863eccd014ed787c04c74087d5bac"><rect x="20.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#t11f863eccd014ed787c04c74087d5bac)"><g class="toytree-mark-Toytree" id="td614057aff934b3398eea3666aa889dc"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 185.2 218.7 L 185.2 241.7 L 262.3 241.7" id="5,0" style=""></path><path d="M 185.2 218.7 L 185.2 195.8 L 262.3 195.8" id="5,1" style=""></path><path d="M 108.1 184.4 L 108.1 150.0 L 262.3 150.0" id="6,2" style=""></path><path d="M 185.2 81.3 L 185.2 104.2 L 262.3 104.2" id="7,3" style=""></path><path d="M 185.2 81.3 L 185.2 58.3 L 262.3 58.3" id="7,4" style=""></path><path d="M 108.1 184.4 L 108.1 218.7 L 185.2 218.7" id="6,5" style=""></path><path d="M 31.0 132.8 L 31.0 184.4 L 108.1 184.4" id="8,6" style=""></path><path d="M 31.0 132.8 L 31.0 81.3 L 185.2 81.3" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(262.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(262.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(262.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-31.122" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Resolved</text></g></g><g class="toyplot-coordinates-Cartesian" id="tbb2e2d17d46b405ea6eac96f6038af1c"><clipPath id="tcd62e35896ba418fba8f4646196835b3"><rect x="310.0" y="40.0" width="270.0" height="220.0"></rect></clipPath><g clip-path="url(#tcd62e35896ba418fba8f4646196835b3)"><g class="toytree-mark-Toytree" id="tb001540957c9496c8f3cb567a5d87a28"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.0 150.0 L 321.0 241.7 L 552.3 241.7" id="5,0" style=""></path><path d="M 321.0 150.0 L 321.0 195.8 L 552.3 195.8" id="5,1" style=""></path><path d="M 321.0 150.0 L 321.0 150.0 L 552.3 150.0" id="5,2" style=""></path><path d="M 321.0 150.0 L 321.0 104.2 L 552.3 104.2" id="5,3" style=""></path><path d="M 321.0 150.0 L 321.0 58.3 L 552.3 58.3" id="5,4" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(552.309,241.654)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,195.827)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(552.309,150)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,104.173)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3457)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-13.615" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Star</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# Compare the resolved tree with the star tree.
partial = first.distance.get_treedist_quartets(star)
```


```python
# Show counts and scores affected by missing resolution.
partial[["R1", "R2", "do_not_conflict", "explicitly_agree", "strict_joint_assertions"]]
```




    R1                         5.0
    R2                         0.0
    do_not_conflict            0.0
    explicitly_agree           1.0
    strict_joint_assertions    NaN
    dtype: float64



`do_not_conflict` is zero in dissimilarity mode because there are no contradictory resolved quartets. `explicitly_agree` is one because none is resolved the same way in both trees. `strict_joint_assertions` is undefined (`NaN`): no quartet is resolved in both. Missing evidence is not automatically agreement.

## Score definitions

The table gives **dissimilarity** formulas; `similarity=True` returns their complements. A zero denominator yields `NaN`, without changing valid counts or other scores.

| Series key | Dissimilarity |
|---|---|
| `do_not_conflict` | `D / N` |
| `explicitly_agree` | `1 − S/N` |
| `strict_joint_assertions` | `1 − S/(S+D)` |
| `semistrict_joint_assertions` | `1 − S/(S+D+U)` |
| `steel_and_penny` | `1 − (S+U)/N` |
| `symmetric_difference` | `(2D+R1+R2)/(2D+2S+R1+R2)` |
| `symmetric_divergence` | `(2D+R1+R2)/N` |
| `similarity_to_reference` | `1 − [S+(R1+R2+U)/3]/Q` |
| `marczewski_steinhaus` | `(2D+R1+R2)/(2D+S+R1+R2)` |

Some criteria do not give zero dissimilarity for identical unresolved trees. They measure particular kinds of agreement, not necessarily metric distances. With fewer than four tips all counts are zero and all scores undefined.

The implementation enumerates all quartets, requiring combinatorial time and memory. Ten tips have 210 quartets, while 100 tips have 3,921,225. Rooting, drawing orientation, branch lengths, and root stems do not affect the comparison. Collapse edges explicitly if you want their relationships treated as unresolved.

The [CLI comparison workflow](cli-analysis.md#compare-trees) uses a default budget of 1,000,000 quartets, checked before enumeration. Raise `--max-quartets` deliberately for larger comparisons. Python imposes no size limit. Undefined scores remain `NaN` in Python and become `null` in CLI JSON.

## Validation

Our tests independently classify four-tip subsets using graph distances and verify each score from the resulting counts. They cover identical, conflicting and unresolved inputs, small trees, input order, and rerooting. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/distance/README.md) for reproducible checks and their limits.

## References

[Estabrook, McMorris and Meacham (1985)](https://doi.org/10.2307/2413326) introduce quartet agreement criteria. [Steel and Penny (1993)](https://doi.org/10.1093/sysbio/42.2.126) study tree-comparison metrics. The [Quartet reference](https://ms609.github.io/Quartet/reference/SimilarityMetrics.html) collects the formulas and their sources.
