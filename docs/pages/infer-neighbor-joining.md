<div class="nb-md-page-hook" aria-hidden="true"></div>

# Neighbor joining

Neighbor joining (NJ) estimates an **unrooted tree** from pairwise evolutionary distances. It seeks a branching structure and edge lengths that explain those distances without assuming a molecular clock. If distances exactly describe an additive tree, NJ can recover its unrooted relationships; noisy distances generally cannot all be reproduced.

[Saitou and Nei (1987)](https://doi.org/10.1093/oxfordjournals.molbev.a040454) introduced the method. Use [UPGMA](infer-upgma.md) when a clocklike hierarchy is appropriate, or [BIONJ](infer-bionj.md) for variance-weighted distance reduction.

For an alignment-to-tree workflow, see [Mismatch and corrected distances](infer-sequence-distances.md). To fit nonnegative lengths while preserving a topology, see [Fit branch lengths to distances](infer-distance-fit.md).


```python
import toytree
```

## Recover a known tree

Start with distances measured on a small tree whose tips are not all equally distant from its display root. Keeping a labeled DataFrame preserves taxon names. This exact-data example separates algorithm behavior from uncertainty in distances estimated from sequences.


```python
# Create a known nonclocklike tree and retain names in its distance matrix.
truth = toytree.tree("((a:1,b:2):2,(c:1,d:3):1,e:2);")

# Measure exact pairwise distances while retaining taxon labels.
distances = truth.distance.get_tip_distance_matrix(df=True)
```


```python
# Infer an unrooted tree from the labeled distances.
inferred = toytree.infer.matrix_to_nj(distances)
```


```python
# Compare the known tree with its reconstruction.
toytree.mtree([truth, inferred]).draw(
    shape=(1, 2), layout="r", width=580, height=300,
    tip_labels_style={"font-size": 14},
    label=['Generating tree', 'Neighbor joining'], scale_bar=True,
);
```


<div class="toyplot" id="t67a211bf2ae441a3ad5c6b1a43be079f" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="580.0px" height="300.0px" viewBox="0 0 580.0 300.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0d071065a05b4b51a5c13001330798bd"><g class="toyplot-coordinates-Cartesian" id="ta5c90902893a4bcaaceba184158e234a"><clipPath id="tb352b68e0fed441e858f36ab105fb9c7"><rect x="30.0" y="65.06639780609777" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#tb352b68e0fed441e858f36ab105fb9c7)"></g><g class="toyplot-coordinates-Axis" id="t228157c4473e4913bfc7d1e6cc1cfd84" transform="translate(30.0,245.06639780609777)"><line x1="0.9947765400113706" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113706" y1="0" x2="0.9947765400113706" y2="-5.0" style=""></line><line x1="58.82330590811811" y1="0" x2="58.82330590811811" y2="-5.0" style=""></line><line x1="116.65183527622484" y1="0" x2="116.65183527622484" y2="-5.0" style=""></line><line x1="174.4803646443316" y1="0" x2="174.4803646443316" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113706,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811811,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622484,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.4803646443316,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="td4f2e52644414b7a99e6081be80f6330"><clipPath id="t4f11ad11a9e94ccaa697e9834ef2df1f"><rect x="20.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t4f11ad11a9e94ccaa697e9834ef2df1f)"><g class="toytree-mark-Toytree" id="t46b120fb69924d1289c914e1585186ab"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 146.7 201.2 L 146.7 221.7 L 204.5 221.7" id="5,0" style=""></path><path d="M 146.7 201.2 L 146.7 180.8 L 262.3 180.8" id="5,1" style=""></path><path d="M 88.8 119.6 L 88.8 140.0 L 146.7 140.0" id="6,2" style=""></path><path d="M 88.8 119.6 L 88.8 99.2 L 262.3 99.2" id="6,3" style=""></path><path d="M 31.0 126.4 L 31.0 58.3 L 146.7 58.3" id="7,4" style=""></path><path d="M 31.0 126.4 L 31.0 201.2 L 146.7 201.2" id="7,5" style=""></path><path d="M 31.0 126.4 L 31.0 119.6 L 88.8 119.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(204.48,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(262.309,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(146.652,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(262.309,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g><g class="toytree-TipLabel" transform="translate(146.652,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g></g></g></g><g transform="translate(155.0,42.0)"><text x="-51.737" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Generating tree</text></g></g><g class="toyplot-coordinates-Cartesian" id="t2c1c75785fad4a72b6940cbf57f0c86b"><clipPath id="t29d7fe643f09443c98c5db826d92b732"><rect x="320.0" y="65.06639780609777" width="250.0" height="180.0"></rect></clipPath><g clip-path="url(#t29d7fe643f09443c98c5db826d92b732)"></g><g class="toyplot-coordinates-Axis" id="t1412ebfe68cc4e0689e23e9b0f6fa4b4" transform="translate(320.0,245.06639780609777)"><line x1="0.9947765400113194" y1="0" x2="232.30889401243832" y2="0" style=""></line><g><line x1="0.9947765400113194" y1="0" x2="0.9947765400113194" y2="-5.0" style=""></line><line x1="58.82330590811807" y1="0" x2="58.82330590811807" y2="-5.0" style=""></line><line x1="116.65183527622482" y1="0" x2="116.65183527622482" y2="-5.0" style=""></line><line x1="174.48036464433156" y1="0" x2="174.48036464433156" y2="-5.0" style=""></line><line x1="232.30889401243832" y1="0" x2="232.30889401243832" y2="-5.0" style=""></line></g><g><g transform="translate(0.9947765400113194,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g transform="translate(58.82330590811807,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g transform="translate(116.65183527622482,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g transform="translate(174.48036464433156,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g transform="translate(232.30889401243832,6.0)"><text x="-2.78" y="8.555" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:10.0px;font-weight:normal;stroke:none;vertical-align:baseline;white-space:pre">0</text></g></g></g></g><g class="toyplot-coordinates-Cartesian" id="t753f64eaf9a843db87607fd68f2d24b2"><clipPath id="t7ab0acadba5e4043ab894bc444f84d0e"><rect x="310.0" y="40.0" width="270.0" height="200.0"></rect></clipPath><g clip-path="url(#t7ab0acadba5e4043ab894bc444f84d0e)"><g class="toytree-mark-Toytree" id="t1c8b6022db3c49a69a7ed5a763a43511"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 321.0 153.6 L 321.0 221.7 L 436.7 221.7" id="7,0" style=""></path><path d="M 436.7 160.4 L 436.7 180.8 L 494.5 180.8" id="5,1" style=""></path><path d="M 436.7 160.4 L 436.7 140.0 L 552.3 140.0" id="5,2" style=""></path><path d="M 378.8 78.8 L 378.8 99.2 L 436.7 99.2" id="6,3" style=""></path><path d="M 378.8 78.8 L 378.8 58.3 L 552.3 58.3" id="6,4" style=""></path><path d="M 321.0 153.6 L 321.0 160.4 L 436.7 160.4" id="7,5" style=""></path><path d="M 321.0 153.6 L 321.0 78.8 L 378.8 78.8" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:14px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(436.652,221.666)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">e</text></g><g class="toytree-TipLabel" transform="translate(494.48,180.833)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">a</text></g><g class="toytree-TipLabel" transform="translate(552.309,140)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">b</text></g><g class="toytree-TipLabel" transform="translate(436.652,99.1668)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g><g class="toytree-TipLabel" transform="translate(552.309,58.3336)"><text x="10.0" y="3.577" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:14.0px;font-weight:300;vertical-align:baseline;white-space:pre">d</text></g></g></g></g><g transform="translate(445.0,42.0)"><text x="-55.615" y="-4.823" style="fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:helvetica;font-size:14.0px;font-weight:bold;stroke:none;vertical-align:baseline;white-space:pre">Neighbor joining</text></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
modules["toyplot/canvas/id"] = "t0d071065a05b4b51a5c13001330798bd";
modules["toyplot/canvas"] = (function(canvas_id)
    {
        return document.querySelector("#" + canvas_id);
    })(modules["toyplot/canvas/id"]);
modules["toyplot.coordinates.Axis"] = (
        function(canvas)
        {
            function sign(x)
            {
                return x < 0 ? -1 : x > 0 ? 1 : 0;
            }

            function mix(a, b, amount)
            {
                return ((1.0 - amount) * a) + (amount * b);
            }

            function log(x, base)
            {
                return Math.log(Math.abs(x)) / Math.log(base);
            }

            function in_range(a, x, b)
            {
                var left = Math.min(a, b);
                var right = Math.max(a, b);
                return left <= x && x <= right;
            }

            function inside(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.min, range, segment.range.max))
                        return true;
                }
                return false;
            }

            function to_domain(range, projection)
            {
                for(var i = 0; i != projection.length; ++i)
                {
                    var segment = projection[i];
                    if(in_range(segment.range.bounds.min, range, segment.range.bounds.max))
                    {
                        if(segment.scale == "linear")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            return mix(segment.domain.min, segment.domain.max, amount)
                        }
                        else if(segment.scale[0] == "log")
                        {
                            var amount = (range - segment.range.min) / (segment.range.max - segment.range.min);
                            var base = segment.scale[1];
                            return sign(segment.domain.min) * Math.pow(base, mix(log(segment.domain.min, base), log(segment.domain.max, base), amount));
                        }
                    }
                }
            }

            var axes = {};

            function display_coordinates(e)
            {
                var current = canvas.createSVGPoint();
                current.x = e.clientX;
                current.y = e.clientY;

                for(var axis_id in axes)
                {
                    var axis = document.querySelector("#" + axis_id);
                    var coordinates = axis.querySelector(".toyplot-coordinates-Axis-coordinates");
                    if(coordinates)
                    {
                        var projection = axes[axis_id];
                        var local = current.matrixTransform(axis.getScreenCTM().inverse());
                        if(inside(local.x, projection))
                        {
                            var domain = to_domain(local.x, projection);
                            coordinates.style.visibility = "visible";
                            coordinates.setAttribute("transform", "translate(" + local.x + ")");
                            var text = coordinates.querySelector("text");
                            text.textContent = domain.toFixed(2);
                        }
                        else
                        {
                            coordinates.style.visibility= "hidden";
                        }
                    }
                }
            }

            canvas.addEventListener("click", display_coordinates);

            var module = {};
            module.show_coordinates = function(axis_id, projection)
            {
                axes[axis_id] = projection;
            }

            return module;
        })(modules["toyplot/canvas"]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t228157c4473e4913bfc7d1e6cc1cfd84",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.0172021760000005}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
(function(axis, axis_id, projection)
        {
            axis.show_coordinates(axis_id, projection);
        })(modules["toyplot.coordinates.Axis"],"t1412ebfe68cc4e0689e23e9b0f6fa4b4",[{"domain": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 0.3059234979839999, "min": -4.017202176}, "range": {"bounds": {"max": Infinity, "min": -Infinity}, "max": 250.0, "min": 0.0}, "scale": "linear"}]);
})();</script></div></div>


The drawings may arrange branches differently: NJ does not identify an ancestral root. Here the inferred tree reproduces all tip-to-tip distances. Rooting for a biological interpretation requires additional information.

## Check the distance fit

Diagnostics compare each unordered pair once and return labeled matrices plus scalar summaries. They do not estimate support or confidence. See the shared [diagnostic definitions](infer-distance-fit.md#distance-diagnostics).


```python
# Compare inferred path lengths with the input distances.
fit = toytree.infer.distance_tree_diagnostics(inferred, distances)

# Show the root-mean-square residual in the original distance units.
print(fit["rmse"])
```

    0.0



```python
# Inspect signed residuals: fitted minus observed distances.
fit["residuals"]
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>a</th>
      <th>b</th>
      <th>c</th>
      <th>d</th>
      <th>e</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>b</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>c</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>d</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>e</th>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



<a id="distance-matrices"></a>
## Shared distance-matrix requirements

Supply a square, finite, real, nonnegative matrix with a zero diagonal and symmetry within the documented numerical tolerances. Triangle inequalities are not required. DataFrame row and column names must match in order and be unique and nonempty, including after conversion to strings. Unnamed arrays receive numeric string labels. Accepted numerical noise is canonicalized on a copy; inputs remain unchanged.

NJ and BIONJ require at least three taxa. UPGMA also accepts one or two. Distance fitting and diagnostics require at least two and an exact match to the tree's unique tip labels. Undefined sequence distances must be resolved before tree inference; silently filling NaNs changes the analysis.

## Inputs and negative branches

Inconsistent distances can produce negative edges. The default preserves these estimates and warns once; `negative_edges="raise"` rejects them. Neither choice silently clips lengths. Some downstream methods require nonnegative lengths, so inspect diagnostics before using an inferred tree in those analyses.


```python
# These three distances require a negative limb in an exact tree fit.
inconsistent = [[0, 1, 1], [1, 0, 10], [1, 10, 0]]

# Preserve and warn about the negative joining estimate.
candidate = toytree.infer.matrix_to_nj(inconsistent)

# Signed paths remain available for diagnosis.
check = toytree.infer.distance_tree_diagnostics(candidate, inconsistent)

# Display the number and size of negative estimates.
print(check["negative_edge_count"])
print(check["min_edge_length"])
```

    1
    -4.0


    /home/deren/Documents/tools/toytree/toytree/infer/src/_distance_inference.py:167: UserWarning: Inferred 1 negative edge lengths (minimum -4); estimates are not clipped.
      return _joining_validated(*validate_matrix(data, 3), negative_edges, bionj)


Equal joining scores are resolved deterministically from matrix order, allowing for floating-point roundoff. Different ordering can give different resolutions of a tie. Exact-zero internal edges are contracted; no branch-support values are inferred.

## Validation

We developed numerical and structural tests to check matrix validation, taxon preservation, branch lengths, and distance recovery. Independent comparisons use ape and SciPy, alongside clocklike and nonclocklike simulations. See the [test and validation summary](https://github.com/eaton-lab/toytree/blob/master/validation/distance_inference/README.md) for results and limits.
