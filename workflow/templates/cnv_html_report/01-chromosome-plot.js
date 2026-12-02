class YCursor {
  constructor(config) {
    this.parent = config?.element ? config.element : document.body;
    this.fontSize = config?.fontSize ? config.fontSize : "0.8rem";
    this.width = config?.width ? config.width : 100;
    this.labelMargin = config?.labelMargin
      ? config.labelMargin
      : { top: 2, right: 5, bottom: 5, left: 5 };
    this.textHeight = getTextDimensions("0,", this.fontSize)[1];
    this.labelHeight =
      this.textHeight + this.labelMargin.top + this.labelMargin.bottom;
    this.yScale = config?.yScale ? config.yScale : null;
    this.secondaryYScale = config?.secondaryYScale
      ? config.secondaryYScale
      : null;
    // Applied to the raw inverted value before display - lets callers whose
    // axis relabels its ticks (e.g. the baseline-relabeled copy-number/log2
    // axes) show the same relabeled number the axis itself prints at that
    // row, instead of the raw underlying value.
    this.format = config?.format ? config.format : (v) => v.toLocaleString();
    this.secondaryFormat = config?.secondaryFormat
      ? config.secondaryFormat
      : (v) => v.toLocaleString();
    this.hidden = config?.hidden ? config.hidden : true;

    if (this.yScale === null) {
      throw Error("scale cannot be null");
    }

    this.cursor = this.parent
      .append("g")
      .lower()
      .attr("class", "cursor")
      .attr("pointer-events", "none")
      .attr("opacity", this.hidden ? 0 : 1);

    this.cursor
      .append("line")
      .attr("class", "cursor-line")
      .attr("x1", 0)
      .attr("x2", this.width)
      .attr("stroke", "black");

    this.cursor
      .append("rect")
      .attr("class", "cursor-label primary")
      .attr("y", -this.labelHeight)
      .attr("height", this.labelHeight)
      .attr("rx", 3)
      .attr("stroke", "black")
      .attr("fill", "white");

    this.cursor
      .append("text")
      .attr("class", "primary")
      .attr("x", 5)
      .attr("fill", "black")
      .attr("font-size", this.fontSize)
      .attr("alignment-baseline", "baseline");

    if (this.secondaryYScale !== null) {
      this.cursor
        .append("rect")
        .attr("class", "cursor-label secondary")
        .attr("y", -this.labelHeight)
        .attr("height", this.labelHeight)
        .attr("rx", 3)
        .attr("stroke", "black")
        .attr("fill", "white");

      this.cursor
        .append("text")
        .attr("class", "secondary")
        .attr("fill", "black")
        .attr("font-size", this.fontSize)
        .attr("alignment-baseline", "baseline");
    }
  }

  show() {
    this.hidden = false;
    this.cursor.attr("opacity", 1);
  }

  hide() {
    this.hidden = true;
    this.cursor.attr("opacity", 0);
  }

  set(y) {
    let label = this.format(this.yScale.invert(y));
    let textWidth = getTextDimensions(label, this.fontSize)[0];
    let labelWidth = textWidth + this.labelMargin.left + this.labelMargin.right;

    this.cursor.attr("opacity", 1).attr("transform", `translate(0,${y})`);

    if (this.secondaryYScale !== null) {
      let secondaryLabel = this.secondaryFormat(this.secondaryYScale.invert(y));
      let secondaryTextWidth = getTextDimensions(
        secondaryLabel,
        this.fontSize
      )[0];
      let secondaryLabelWidth =
        secondaryTextWidth + this.labelMargin.left + this.labelMargin.right;

      this.cursor
        .select(".cursor-label.secondary")
        .attr("width", secondaryLabelWidth)
        .attr(
          "transform",
          `translate(${this.width + 5}, ${this.labelHeight / 2})`
        );
      this.cursor
        .select("text.secondary")
        .attr(
          "transform",
          `translate(${this.width + 5 + this.labelMargin.left}, ${this.labelHeight / 2 - this.labelMargin.bottom
          })`
        )
        .text(secondaryLabel);
    }

    this.cursor
      .select(".cursor-label.primary")
      .attr("width", labelWidth)
      .attr(
        "transform",
        `translate(${-(5 + labelWidth)}, ${this.labelHeight / 2})`
      );
    this.cursor
      .select("text.primary")
      .attr(
        "transform",
        `translate(${-(5 + labelWidth)}, ${this.labelHeight / 2 - this.labelMargin.bottom
        })`
      )
      .text(label);
  }
}

class XCursor {
  constructor(config) {
    this.parent = config?.element ? config.element : document.body;
    this.fontSize = config?.fontSize ? config.fontSize : "0.8rem";
    this.height = config?.height ? config.height : 100;
    this.labelMargin = config?.labelMargin
      ? config.labelMargin
      : { top: 2, right: 5, bottom: 5, left: 5 };
    this.labelHeight = getTextDimensions("0,", this.fontSize)[1];
    this.xScale = config?.xScale ? config.xScale : null;
    // Turns the x-scale value under the cursor into the label text. The
    // owning plot overrides this in Gene Focus mode, where the scale is in
    // data-point indices rather than base pairs.
    this.format = config?.format ? config.format : (v) => Math.floor(v).toLocaleString();
    this.hidden = true;

    if (this.xScale === null) {
      throw Error("scale cannot be null");
    }

    this.cursor = this.parent
      .append("g")
      .lower()
      .attr("class", "vertical-cursor cursor")
      .attr("opacity", this.hidden ? 0 : 1);

    this.cursor
      .append("line")
      .attr("class", "cursor-line")
      .attr("y1", 0)
      .attr("y2", this.height)
      .attr("stroke", "black");

    this.cursor
      .append("rect")
      .attr("class", "cursor-label")
      .attr("y", this.height + 5)
      .attr(
        "height",
        this.labelHeight + this.labelMargin.top + this.labelMargin.bottom
      )
      .attr("rx", 3)
      .attr("stroke", "black")
      .attr("fill", "white");

    this.cursor
      .append("text")
      .attr("x", 5)
      .attr("y", this.height + 5 + this.labelMargin.top + this.labelHeight)
      .attr("fill", "black")
      .attr("font-size", this.fontSize);
  }

  show() {
    this.hidden = false;
    this.cursor.attr("opacity", 1);
  }

  hide() {
    this.hidden = true;
    this.cursor.attr("opacity", 0);
  }

  set(x) {
    let verticalLabel = this.format(this.xScale.invert(x));
    let verticalLabelWidth = getTextDimensions(verticalLabel, this.fontSize)[0];

    this.cursor.attr("opacity", 1).attr("transform", `translate(${x}, 0)`);

    this.cursor
      .select(".cursor-label")
      .attr("x", -verticalLabelWidth / 2 - this.labelMargin.left)
      .attr(
        "width",
        verticalLabelWidth + this.labelMargin.left + this.labelMargin.right
      );
    this.cursor
      .select("text")
      .attr("x", -verticalLabelWidth / 2)
      .text(verticalLabel);
  }
}

class ChromosomePlot extends EventTarget {
  #data;
  #activeCaller;
  #fitToData;
  #cytobands;
  #plotArea;
  #lrArea;
  #bafArea;
  #ratios;
  #segments;
  #showAllData;
  #isZooming = false;
  #animationFrameId = null;
  #zoomEndTimeout = null;
  #animationDurationOriginal = 500;
  #cancerGeneColoring = false;
  #showSomaticVariants = false;
  #somaticVariantsAllGenes = false;
  #somaticVariantGroup;
  #equalDistance;
  #highlightedRegion;
  #highlightedRegions;
  #canvas;
  #ctx;
  #activeCancerGeneRoles = new Set();
  #geneMenu = null;
  #outOfRangeGroup;
  #integerGridGroup;
  #baselineRefGroup;
  #diploidRefGroup;

  constructor(config) {
    super();

    this.#showAllData = config?.showAllData ? config.showAllData : false;
    this.#equalDistance = config?.equalDistance ? config.equalDistance : false;
    this.#highlightedRegion = null;
    this.element = config?.element ? config.element : document.body;
    this.name = config?.name ? config.name : "";
    this.#data = config?.data;
    this.#activeCaller = config?.caller ? config.caller : 0;
    this.zoomRange = [0, this.length];
    this.minZoomRange = config?.minZoomRange ? config.minZoomRange : 20;
    // In Gene Focus (equalDistance) mode, this.xScale's domain is in data
    // -point-index units, not base pairs - minZoomRange is a bp quantity, so
    // using it directly there would apply a "20 bp" floor as if it meant "20
    // data points", which is meaningless (could be far more or far less than
    // 20bp of actual genomic distance depending on local probe density). Use
    // this much smaller, unit-appropriate floor instead - see #minZoomRange.
    this.minZoomRangeDataPoints = config?.minZoomRangeDataPoints ? config.minZoomRangeDataPoints : 5;
    // Context padding applied when jumping to a specific region (e.g. the
    // results table's "view" link), added on each side so the region isn't
    // shown at its exact bounds with no surrounding context. In normal
    // (bp) mode this is 50% of the region's own width per side, capped at
    // maxContextPadding so a huge call doesn't zoom all the way out to a
    // many-Mb view. In Gene Focus (equalDistance, datapoint-indexed) mode a
    // percentage of the range isn't a meaningful unit, so a flat number of
    // datapoints (contextPaddingDataPoints) is used per side instead.
    this.maxContextPadding = config?.maxContextPadding ? config.maxContextPadding : 10000000;
    this.contextPaddingDataPoints = config?.contextPaddingDataPoints ? config.contextPaddingDataPoints : 10;
    this.yZoomFactor = 1;
    this.#fitToData = config?.fitToData ? config.fitToData : false;
    this.baselineOffset = config?.baselineOffset ? config.baselineOffset : 0;
    this.simulatePurity = config?.simulatePurity
      ? config.simulatePurity
      : false;
    this.roundSegmentsToInteger = config?.roundSegmentsToInteger
      ? config.roundSegmentsToInteger
      : false;
    this.viewMode = config?.viewMode ? config.viewMode : "log2";
    this.tc = config?.tc ? config.tc : 1;
    this.animationDuration = config?.animationDuration
      ? config.animationDuration
      : 500;
    this.height = config?.height ? config.height : 400;
    this.widePlotWidth = config?.widePlotWidth ? config.widePlotWidth : false;
    this.width = this.widePlotWidth ? this.widePlotWidth : (config?.width ? config.width : 800);
    this.margin = config?.margin
      ? config.margin
      : {
        top: 10,
        right: 60,
        bottom: 40,
        left: 60,
        between: 40,
      };

    this.cytobandHeight = this.#data.cytobands ? 10 : 0;
    if (this.cytobandHeight > 0) {
      this.margin.top += this.cytobandHeight + this.margin.top;
    }

    this.plotHeight =
      (this.height -
        this.margin.top -
        this.margin.between -
        this.margin.bottom) /
      2;

    this.xScale = d3
      .scaleLinear()
      .domain([0, this.length])
      .range([0, this.width - this.margin.left - this.margin.right]);
    this.ratioYScale = d3.scaleLinear().range([this.plotHeight, 0]);
    this.cnYScale = d3.scaleLog().base(2).range([this.plotHeight, 0]);
    this.bafYScale = d3
      .scaleLinear()
      .domain([0, 1])
      .range([this.plotHeight, 0]);

    // Copy number is not a stable anchor across baseline changes: the
    // baseline offset is the user's tumor-ploidy hypothesis and is baked
    // directly into #toAbsoluteCopyNumber's psi, so data (and therefore
    // these tick positions) genuinely move when baseline or TC change - see
    // #toAbsoluteCopyNumber. Axis labels are always the plain, standard
    // whole-number copy number at whatever row that ends up being - no
    // relabeling needed.
    const cnTicks = () => {
      const [domainMin, domainMax] = this.ratioYScale.domain();
      return integerLabelsInRange(Math.max(0, domainMin), domainMax, 5);
    };

    this.xAxis = (g) => {
      const axis = d3.axisBottom(this.xScale).ticks(5);
      if (this.equalDistance) {
        // The scale is in data-point indices here, which mean nothing to a
        // reader (and small ones look like chromosome numbers), so label
        // each tick with the genomic position of the data point under it.
        axis.tickFormat((i) => this.#formatMb(this.#positionAtIndex(i)));
      }
      g.call(axis);
    };
    this.ratioYAxis = (g) => {
      const axis = d3.axisLeft(this.ratioYScale);
      if (this.viewMode === "copyNumber") {
        axis.tickValues(cnTicks()).tickFormat(d3.format("d"));
      } else {
        axis.ticks(8);
      }
      g.call(axis);
    };
    this.cnYAxis = (g) => {
      if (this.viewMode === "copyNumber") {
        // Mirrors ratioYAxis's own ticks.
        g.call(d3.axisRight(this.ratioYScale).tickValues(cnTicks()).tickFormat(d3.format("d")));
      } else {
        g.call(d3.axisRight(this.cnYScale).ticks(5));
      }
    };
    this.bafYAxis = (g) => g.call(d3.axisLeft(this.bafYScale).ticks(5));
    this.bafYAxisRight = (g) => g.call(d3.axisRight(this.bafYScale).ticks(5));

    this.svg = d3.select(this.element);
    if (this.widePlotWidth) {
      this.svg
        .attr("width", this.width)
        .attr("height", this.height)
        .style("max-width", "none")
        .style("height", "intrinsic");
    } else {
      this.svg
        .attr("preserveAspectRatio", "xMinYMin meet")
        .attr("viewBox", [0, 0, this.width, this.height])
        .attr("style", "height: auto; height: intrinsic;");
    }

    this.#drawAxes();

    this.svg
      .append("clipPath")
      .attr("id", "lr-area-clip")
      .append("rect")
      .attr("width", this.width - this.margin.left - this.margin.right)
      .attr("height", this.plotHeight);

    this.svg
      .append("clipPath")
      .attr("id", "annotation-clip")
      .append("rect")
      .attr("width", this.width - this.margin.left - this.margin.right)
      .attr("height", 2 * this.plotHeight + this.margin.between);

    this.#plotArea = this.svg
      .append("g")
      .attr("transform", `translate(${this.margin.left},${this.margin.top})`)
      .attr("class", "plot-area");

    if (this.#data.cytobands) {
      this.#cytobands = this.svg
        .append("g")
        .attr("clip-path", "url(#lr-area-clip)")
        .attr("transform", `translate(${this.margin.left},10)`)
        .attr("class", "cytobands-area");
    }

    this.#lrArea = this.#plotArea
      .append("g")
      .attr("id", "lr-plot")
      .attr("clip-path", "url(#lr-area-clip)");
    this.#bafArea = this.#plotArea
      .append("g")
      .attr("id", "baf-plot")
      .attr("clip-path", "url(#lr-area-clip)")
      .attr(
        "transform",
        `translate(0, ${this.plotHeight + this.margin.between})`
      );

    this.#integerGridGroup = this.#lrArea
      .append("g")
      .attr("class", "integer-cn-gridlines");

    // Parented to #plotArea, not #lrArea: the marker extends to negative x
    // (into the left margin, pointing at the axis), which #lrArea's
    // clip-path (starting at x=0) would otherwise cut off.
    this.#baselineRefGroup = this.#plotArea
      .append("g")
      .attr("class", "baseline-ref-line");

    this.#diploidRefGroup = this.#lrArea
      .append("g")
      .attr("class", "diploid-ref-line");

    this.#ratios = this.#lrArea
      .append("g")
      .attr("class", "ratios")
      .attr("data-chromosome", this.data.chromosome)
      .attr("data-caller", this.#activeCaller);
    this.#segments = this.#lrArea
      .append("g")
      .attr("class", "segments")
      .attr("data-chromosome", this.data.chromosome)
      .attr("data-caller", this.#activeCaller);

    // Group for out-of-range indicators — lives in plotArea (not clipped)
    this.#outOfRangeGroup = this.#plotArea
      .append("g")
      .attr("id", "out-of-range-indicators");

    this.#setLabels();

    this.initialiseMousetrap();

    // Above the mousetrap so the markers get hover events, below the gene
    // labels so the labels keep their own hover and click handling.
    this.#somaticVariantGroup = this.#plotArea
      .append("g")
      .attr("class", "somatic-variant-container")
      .attr("clip-path", "url(#annotation-clip)");

    this.annotations = this.#plotArea
      .append("g")
      .attr("class", "annotation-container");

    // Setup Canvas for high-performance scatter rendering
    this.#setupCanvas();

    this.#geneMenu = d3.select("body").select(".gene-link-menu");
    if (this.#geneMenu.empty()) {
      this.#geneMenu = d3
        .select("body")
        .append("div")
        .attr("class", "gene-link-menu hidden");

      document.addEventListener("click", (e) => {
        if (!e.target.closest(".annotation-label, .annotation-label-background, .gene-link-menu")) {
          this.#geneMenu.classed("hidden", true);
        }
      });
    }

    this.update();
  }

  set activeCaller(caller) {
    if (this.#activeCaller !== caller) {
      // In Gene Focus mode the zoom range is in the old caller's data-point
      // indices, which point elsewhere in the new caller's data. Remember a
      // zoomed-in view as a genomic region so the same region can be shown.
      let region = null;
      if (this.equalDistance) {
        const [i0, i1] = this.zoomRange;
        if (i0 > 0 || i1 < this.length) {
          // i1 is an exclusive end; use the last data point actually in view
          // so switching back and forth doesn't widen the view each time.
          region = [this.#positionAtIndex(i0), this.#positionAtIndex(i1 - 1)];
        }
      }
      this.#activeCaller = caller;
      this.#ratios.attr("data-caller", caller);
      if (this.equalDistance) {
        if (region) {
          this.zoomTo(this.getRatioIndex(region[0]), this.getRatioIndex(region[1]) + 1);
        } else {
          this.resetZoom();
        }
      }
      this.update();
    }
  }

  get activeCaller() {
    return this.#activeCaller;
  }

  set fitToData(fitToData) {
    this.#fitToData = fitToData;
    this.update();
  }

  get fitToData() {
    return this.#fitToData;
  }

  set showAllData(x) {
    this.#showAllData = x;
    this.update();
  }

  get showAllData() {
    return this.#showAllData;
  }

  get data() {
    return this.#data;
  }

  setData(data, start, end) {
    const prevChromosome = this.data.chromosome;

    if (data && data.chromosome !== prevChromosome) {
      // this.#highlightedRegions = []; // Do not clear on data change
      this.#data = data;
      if (!start && !end) {
        this.resetZoom();
      }
      this.#drawAxes();
    }

    if (start || end) {
      if (this.equalDistance) {
        start = this.getRatioIndex(start);
        end = this.getRatioIndex(end);
      }
      // Add context padding so jumping to a specific region shows some
      // flanking context, not just its exact bounds. In Gene Focus mode
      // (datapoint-indexed) always pad by a flat number of datapoints, since
      // a percentage of the datapoint-count range is not a meaningful unit
      // there. Otherwise pad by 50% of the region's own width per side,
      // capped at maxContextPadding so a huge call doesn't zoom all the way
      // out. zoomTo's own minimum-zoom floor still applies afterward as a
      // safety net for regions too narrow for this to matter.
      const padding = this.equalDistance
        ? this.contextPaddingDataPoints
        : Math.min((end - start) * 0.5, this.maxContextPadding);
      this.zoomTo(start - padding, end + padding);
    }

    this.#ratios.attr("data-chromosome", this.data.chromosome);
    this.#segments.attr("data-chromosome", this.data.chromosome);

    this.update();
  }

  setSimulatePurity(active) {
    this.simulatePurity = active;
    this.update();
  }

  setRoundSegmentsToInteger(active) {
    this.roundSegmentsToInteger = active;
    this.update();
  }

  setViewMode(mode) {
    this.viewMode = mode;
    this.svg
      .select("#primary-y-label")
      .text(mode === "copyNumber" ? "Copy number" : "log2 ratio");
    this.update();
  }

  setTc(tc) {
    if (tc != this.tc) {
      this.tc = tc;
      this.update();
    }
  }

  // Standard tumor-purity/ploidy absolute-copy-number correction (the same
  // formula used in ASCAT/Sequenza-style models, and identical to
  // 03-results-table.js's #toAbsoluteCopyNumber): psi is the tumor's assumed
  // baseline ploidy - a raw log2 ratio of 0 (no observed deviation) resolves
  // to exactly psi copies. baselineOffset IS the user's ploidy hypothesis
  // (psi = 2 * 2^baselineOffset, so baselineOffset=0 means "assume diploid"),
  // baked directly into this formula rather than applied as a post-hoc axis
  // relabeling - the two are only equivalent at tc=1 (100% purity), since the
  // (1-tc)*2 normal-cell-contamination term doesn't scale with psi. This
  // means adjusting the baseline DOES move plotted data whenever TC<100%,
  // matching the table's/anchor-tracking's existing model instead of
  // contradicting it.
  #toAbsoluteCopyNumber(x, isSegment) {
    const tc = this.simulatePurity ? this.tc : 1;
    const psi = 2 * 2 ** this.baselineOffset;
    let adjCopies = (2 ** x * (tc * psi + 2 * (1 - tc)) - 2 * (1 - tc)) / tc;
    if (isSegment && this.roundSegmentsToInteger) {
      adjCopies = Math.round(adjCopies);
    }
    return Math.max(adjCopies, MIN_COPY_NUMBER);
  }

  get #slidingWindowMinValue() {
    return this.viewMode === "copyNumber" ? MIN_COPY_NUMBER : MIN_LOG2_RATIO;
  }

  transformLog2Ratio(x, isSegment = false) {
    if (x === undefined || x === null || isNaN(x)) return 0;
    const tx = Math.log2(this.#toAbsoluteCopyNumber(x, isSegment) / 2);
    return isFinite(tx) ? tx : (tx < 0 ? -10 : 10);
  }

  transformCopyNumber(x, isSegment = false) {
    if (x === undefined || x === null || isNaN(x)) return 2;
    return this.#toAbsoluteCopyNumber(x, isSegment);
  }

  transformValue(x, isSegment = false) {
    return this.viewMode === "copyNumber"
      ? this.transformCopyNumber(x, isSegment)
      : this.transformLog2Ratio(x, isSegment);
  }

  transformBAF(x) {
    if (x === undefined || x === null || isNaN(x)) return 0.5;
    let tx = x;
    if (this.simulatePurity) {
      tx = (tx - 0.5 * (1 - this.tc)) / this.tc;
      if (tx < 0) {
        tx = 0;
      } else if (tx > 1) {
        tx = 1;
      }
    }
    return isFinite(tx) ? tx : 0.5;
  }

  get length() {
    if (this.equalDistance) {
      return this.#data.callers[this.#activeCaller].ratios.length;
    }
    return this.#data.length;
  }

  // The minimum zoom width in whatever units this.xScale's domain currently
  // uses - data-point indices in Gene Focus mode, base pairs otherwise (see
  // the constructor comment on minZoomRangeDataPoints for why these can't
  // share a single constant).
  get #effectiveMinZoomRange() {
    return this.equalDistance ? this.minZoomRangeDataPoints : this.minZoomRange;
  }

  set equalDistance(equalDistance) {
    this.#equalDistance = equalDistance;
    this.resetZoom();
    this.update();
  }

  get equalDistance() {
    return this.#equalDistance;
  }

  // Inverse of getRatioIndex: the genomic start position of the data point
  // at a Gene Focus x-scale index.
  #positionAtIndex(i) {
    const ratios = this.#data.callers[this.#activeCaller].ratios;
    if (!ratios || ratios.length === 0) {
      return 0;
    }
    const idx = Math.min(ratios.length - 1, Math.max(0, Math.floor(i)));
    return ratios[idx].start;
  }

  // Position in Mb for the Gene Focus x-axis ticks and cursor label. Two
  // decimals normally; more only when zoomed in so far that two would make
  // neighbouring ticks (about a tenth of the visible span apart) identical.
  #formatMb(bp) {
    const [i0, i1] = this.xScale.domain();
    const spanMb = Math.abs(this.#positionAtIndex(i1) - this.#positionAtIndex(i0)) / 1e6;
    const decimals = spanMb > 0 ? Math.max(2, Math.ceil(-Math.log10(spanMb / 10))) : 2;
    return (bp / 1e6).toFixed(Math.min(decimals, 6));
  }

  getRatioIndex(pos) {
    const ratios = this.#data.callers[this.#activeCaller].ratios;
    if (!ratios || ratios.length === 0) {
      return 0;
    }
    let l = 0;
    let r = ratios.length - 1;
    let mid;
    while (l <= r) {
      mid = Math.floor((l + r) / 2);
      if (ratios[mid].start < pos) {
        l = mid + 1;
      } else if (ratios[mid].start > pos) {
        r = mid - 1;
      } else {
        return mid;
      }
    }
    return l < ratios.length ? l : ratios.length - 1;
  }

  #plotCytobands() {
    if (!this.#cytobands) {
      return;
    }

    const cytobandPolygon = ({ start, end, direction }) => {
      const s = this.equalDistance ? this.getRatioIndex(start) : start;
      const e = this.equalDistance ? this.getRatioIndex(end) : end;
      const bandWidthPx = this.xScale(e) - this.xScale(s);
      const arrowSize = Math.min(5, bandWidthPx);
      let points;
      switch (direction) {
        case "right":
          points = [
            [this.xScale(s), 0],
            [this.xScale(e) - arrowSize, 0],
            [this.xScale(e), this.cytobandHeight / 2],
            [this.xScale(e) - arrowSize, this.cytobandHeight],
            [this.xScale(s), this.cytobandHeight],
          ];
          break;
        case "left":
          points = [
            [this.xScale(e), 0],
            [this.xScale(s) + arrowSize, 0],
            [this.xScale(s), this.cytobandHeight / 2],
            [this.xScale(s) + arrowSize, this.cytobandHeight],
            [this.xScale(e), this.cytobandHeight],
          ];
          break;
        case "none":
          points = [
            [this.xScale(s), 0],
            [this.xScale(e), 0],
            [this.xScale(e), this.cytobandHeight],
            [this.xScale(s), this.cytobandHeight],
          ];
          break;
        default:
          throw new Error(`invalid cytoband direction: ${direction}`);
      }
      return points.join(" ");
    };

    const cytobandLabel = (d) => {
      const s = this.equalDistance ? this.getRatioIndex(d.start) : d.start;
      const e = this.equalDistance ? this.getRatioIndex(d.end) : d.end;
      const xDomain = this.xScale.domain();
      let visibleWidth, xPos;
      if (
        xDomain[0] > s &&
        xDomain[0] < e &&
        xDomain[1] > s &&
        xDomain[1] < e
      ) {
        // both ends outside
        visibleWidth = xDomain[1] - xDomain[0];
        xPos = xDomain[0] + visibleWidth / 2;
      } else if (xDomain[0] > s && xDomain[0] < e) {
        // hanging out on the left side
        visibleWidth = e - xDomain[0];
        xPos = xDomain[0] + visibleWidth / 2;
      } else if (xDomain[1] > s && xDomain[1] < e) {
        // hanging out on the right side
        visibleWidth = xDomain[1] - s;
        xPos = s + visibleWidth / 2;
      } else if (xDomain[0] > e || xDomain[1] < s) {
        // the band is out of view
        visibleWidth = 0;
        xPos = s;
      } else {
        // the whole band is visible
        visibleWidth = e - s;
        xPos = s + visibleWidth / 2;
      }

      const labelWidth = getTextDimensions(d.name, this.cytobandHeight)[0];

      if (this.xScale(xDomain[0] + visibleWidth) < labelWidth + 4) {
        return {
          label: "",
          x: xPos,
        };
      }

      return {
        label: d.name,
        x: xPos,
      };
    };

    const colorBrightness = (color) => {
      let colorType;
      if (color.indexOf("#") === 0) {
        colorType = "hex";
      } else if (color.indexOf("rgb") === 0) {
        colorType = "rgb";
      } else {
        throw new Error(`unknown color type, should be hex or rgb: ${color}`);
      }

      let m, r, g, b;

      if (colorType === "hex") {
        if (color.length === 7) {
          m = color.substr(1).match(/(\S{2})/g);
        } else if (color.length === 4) {
          m = color.substr(1).match(/(\S{1})/g);
        } else {
          throw new Error(`invalid hex color value: ${color}`);
        }

        if (m) {
          r = parseInt(m[0], 16);
          g = parseInt(m[1], 16);
          b = parseInt(m[2], 16);
        }
      }

      if (colorType === "rgb") {
        m = color.match(/(\d+){3}/g);
        if (m) {
          r = parseInt(m[0]);
          g = parseInt(m[1]);
          b = parseInt(m[2]);
        }
      }

      if (r !== undefined) {
        return (r * 299 + g * 587 + b * 114) / 1000;
      }
    };

    this.#cytobands
      .selectAll(".cytoband-group")
      .data(this.data.cytobands, (d) => [d.name, d.start, d.end, d.giemsa])
      .join(
        (enter) => {
          return enter
            .append("g")
            .classed("cytoband-group", true)
            .call((g) =>
              g
                .append("polygon")
                .attr("points", cytobandPolygon)
                .attr("fill", (d) => d.color)
                .classed("cytoband", true)
                .classed("centromere", (d) => d.giemsa === "acen")
                .on("mouseenter mousemove", (e, d) => {
                  this.showCytobandName(d.name, e);
                })
                .on("mouseout", () => {
                  this.showCytobandName(null);
                })
            )
            .call((g) =>
              g
                .append("text")
                .attr("x", (d) => this.xScale(cytobandLabel(d).x))
                .attr("y", this.cytobandHeight - 2)
                .attr("fill", (d) =>
                  colorBrightness(d.color) < 128 ? "#ffffff" : "#000000"
                )
                .attr("text-anchor", "middle")
                .classed("label", true)
                .style("font-size", `${this.cytobandHeight}px`)
                .style("pointer-events", "none")
                .text((d) => cytobandLabel(d).label)
            );
        },
        (update) => {
          update
            .call((g) =>
              g
                .select(".label")
                .transition()
                .duration(this.animationDuration)
                .attr("x", (d) => this.xScale(cytobandLabel(d).x))
                .text((d) => cytobandLabel(d).label)
            )
            .call((g) =>
              g
                .select(".cytoband")
                .transition()
                .duration(this.animationDuration)
                .attr("points", cytobandPolygon)
            );
        },
        (exit) => exit.remove()
      );
  }

  showCytobandName(name, event) {
    event?.preventDefault();
    d3.select("body")
      .selectAll(".cytoband-name")
      .data(name ? [name] : [], (d) => d)
      .join(
        (enter) => {
          let div = enter
            .append("div")
            .classed("cytoband-name", true)
            .style("position", "fixed")
            .attr("pointer-events", "none");
          div.append("p").text((d) => d);
          if (event?.clientX && event?.clientY) {
            div = div
              .style("top", `${event.clientY + 30}px`)
              .style("left", `${event.clientX}px`);
          }
          return div;
        },
        (update) =>
          update
            .style("top", `${event?.clientY + 20}px`)
            .style("left", `${event?.clientX}px`)
            .text((d) => d),
        (exit) => exit.remove()
      );
  }

  #plotRatios() {
    const self = this;

    let ratioData;
    if (this.equalDistance) {
      const ratios = this.#data.callers[this.#activeCaller].ratios;
      const [xMin, xMax] = this.xScale.domain();
      const startIdx = Math.max(0, Math.floor(xMin));
      const endIdx = Math.min(ratios.length, Math.ceil(xMax));

      ratioData = ratios.slice(startIdx, endIdx).map((p, i) => {
        let tp = { ...p };
        tp.log2 = self.transformValue(tp.log2);
        tp.realStart = tp.start;
        tp.start = startIdx + i;
        tp.end = startIdx + i + 1;
        return tp;
      });
    } else {
      const [x0, x1] = this.xScale.domain();
      ratioData = this.#data.callers[this.#activeCaller].ratios
        .filter((p) => (p.end ?? p.start) >= x0 && p.start <= x1)
        .map((p) => {
          let tp = { ...p };
          tp.log2 = self.transformValue(tp.log2);
          return tp;
        });
    }

    const isSummarized = ratioData.length > MAX_POINTS && !this.#showAllData;
    if (isSummarized) {
      // Offset is 0: td.log2 above is already the fully-transformed display
      // value (not a pre-shifted raw value the threshold needs correcting
      // for), so the floor-clamp threshold needs no adjustment here.
      ratioData = slidingPixelWindow(
        ratioData,
        this.xScale,
        "start",
        "log2",
        0,
        3,
        true,
        this.#slidingWindowMinValue
      );
    }

    ratioData = ratioData.map((d) => {
      let td = { ...d };
      td.caller = self.activeCaller;
      return td;
    });

    // Draw ratios on Canvas (scatter only)
    this.#ctx.save();
    this.#ctx.translate(this.margin.left, this.margin.top);
    // Clip the canvas to prevent points from spilling out of the plot area
    this.#ctx.beginPath();
    this.#ctx.rect(0, 0, this.width - this.margin.left - this.margin.right, this.plotHeight);
    this.#ctx.clip();
    this.#ctx.fillStyle = "#888";
    this.#ctx.globalAlpha = 1.0;

    this.#ctx.beginPath();
    ratioData.forEach((d) => {
      if (!isSummarized || d.mean === undefined) {
        const rawX = this.xScale(this.equalDistance ? (d.start + d.end) / 2 : (d.pos !== undefined ? d.pos : (d.start + d.end) / 2));
        const rawY = this.ratioYScale(d.log2);
        const domain = this.ratioYScale.domain();
        if (d.log2 < domain[0] || d.log2 > domain[1]) return;

        // Pixel alignment
        const x = Math.round(rawX);
        const y = Math.round(rawY);
        
        if (x >= 0 && x <= this.width - this.margin.left - this.margin.right) {
          // Sharp radius 1.2 circles instead of 3x3 squares
          this.#ctx.moveTo(x + 1.2, y);
          this.#ctx.arc(x, y, 1.2, 0, 2 * Math.PI);
        }
      }
    });
    this.#ctx.fill();
    this.#ctx.restore();

    // Use SVG only for summarized data (means/rects)
    const svgData = isSummarized ? ratioData.filter((d) => d.mean !== undefined) : [];

    this.#ratios
      .selectAll(".data-point")
      .data(svgData, (d) => {
        const suffix = "summary";
        return `${d.caller}-${self.data.chromosome}-${d.start}-${d.end}-${suffix}`;
      })
      .join(
        (enter) => {
          // Summarised data
          let g = enter
            .append("g")
            .attr("class", "data-point")
            .attr("opacity", 0);

          g.append("rect")
            .attr("class", "variance-rect")
            .attr("x", (d) => this.xScale(d.start))
            .attr("y", (d) => this.ratioYScale(d.mean ? d.mean + d.sd : 0))
            .attr("width", (d) => this.xScale(d.end) - this.xScale(d.start))
            .attr("height", (d) =>
              isNaN(d.sd)
                ? 0
                : this.ratioYScale(this.ratioYScale.domain()[1] - 2 * d.sd)
            )
            .attr("fill", "#888")
            .attr("opacity", (d) => (isNaN(d.mean) ? 0 : 0.3));

          g.append("line")
            .attr("class", "mean-line")
            .attr("x1", (d) => this.xScale(d.start))
            .attr("x2", (d) => this.xScale(d.end))
            .attr("y1", (d) =>
              isNaN(d.mean) ? this.ratioYScale.range()[0] : this.ratioYScale(d.mean)
            )
            .attr("y2", (d) =>
              isNaN(d.mean) ? this.ratioYScale.range()[0] : this.ratioYScale(d.mean)
            )
            .attr("stroke", "#444")
            .attr("stroke-width", 2)
            .attr("opacity", 0.5);

          return g.transition().duration(this.animationDuration).attr("opacity", 1);
        },
        (update) => {
          update
            .selectAll(".mean-line")
            .data((d) => [d])
            .transition()
            .duration(this.animationDuration)
            .attr("x1", (d) => this.xScale(d.start))
            .attr("x2", (d) => this.xScale(d.end))
            .attr("y1", (d) =>
              isNaN(d.mean) ? this.ratioYScale.range()[0] : this.ratioYScale(d.mean)
            )
            .attr("y2", (d) =>
              isNaN(d.mean) ? this.ratioYScale.range()[0] : this.ratioYScale(d.mean)
            )
            .attr("opacity", (d) => (isNaN(d.mean) ? 0 : 0.5));

          update
            .selectAll(".variance-rect")
            .data((d) => [d])
            .transition()
            .duration(this.animationDuration)
            .attr("x", (d) => this.xScale(d.start))
            .attr("y", (d) =>
              isNaN(d.mean)
                ? this.ratioYScale.range()[0]
                : this.ratioYScale(d.mean + d.sd)
            )
            .attr("width", (d) => this.xScale(d.end) - this.xScale(d.start))
            .attr("height", (d) =>
              isNaN(d.sd)
                ? 0
                : this.ratioYScale(this.ratioYScale.domain()[1] - 2 * d.sd)
            )
            .attr("opacity", (d) => (isNaN(d.mean) ? 0 : 0.3));

          update
            .selectAll(".outlier")
            .data((d) => [d])
            .transition()
            .duration(this.animationDuration)
            .attr("opacity", (d) => (d.hasOutliers ? 1 : 0));

          return update;
        },
        (exit) => {
          exit.transition().duration(this.animationDuration).attr("opacity", 0).remove();
        }
      );
  }

  /**
   * Draw a faint horizontal reference line at every whole-number copy-number
   * position currently visible, so rounded segments have something to
   * visually snap to. Only active in "simulate purity" + "round segments"
   * mode; otherwise the group is cleared.
   */
  #plotIntegerGridlines() {
    if (!(this.viewMode === "log2" && this.simulatePurity && this.roundSegmentsToInteger)) {
      this.#integerGridGroup.selectAll(".integer-cn-gridline").remove();
      return;
    }

    const [cnMin, cnMax] = this.cnYScale.domain();
    const startN = Math.max(0, Math.ceil(cnMin));
    const endN = Math.floor(cnMax);
    const values = [];
    for (let n = startN; n <= endN; n++) {
      values.push(n);
    }
    const plotWidth = this.width - this.margin.left - this.margin.right;

    this.#integerGridGroup
      .selectAll(".integer-cn-gridline")
      .data(values, (d) => d)
      .join(
        (enter) =>
          enter
            .append("line")
            .attr("class", "integer-cn-gridline")
            .attr("x1", 0)
            .attr("x2", plotWidth)
            .attr("y1", (d) => this.cnYScale(d))
            .attr("y2", (d) => this.cnYScale(d))
            .attr("pointer-events", "none")
            // opacity 1 directly, not faded in — see the note on
            // #plotSegments()'s enter clause for why a transition scheduled
            // during a fresh page's initial synchronous construction can
            // get stuck invisible.
            .attr("opacity", 1),
        (update) =>
          update.call((update) =>
            update
              .transition()
              .duration(this.animationDuration)
              .attr("x2", plotWidth)
              .attr("y1", (d) => this.cnYScale(d))
              .attr("y2", (d) => this.cnYScale(d))
          ),
        (exit) => exit.transition().duration(this.animationDuration).attr("opacity", 0).remove()
      );
  }

  /**
   * Small triangle markers at wherever a hypothetically flat (raw log2 = 0,
   * no observed deviation) segment currently plots - i.e. the row that
   * represents exactly psi = 2 * 2^baselineOffset absolute copies (the
   * user's current ploidy hypothesis), or baselineOffset itself in log2
   * terms (log2(psi/2) = baselineOffset). Since data moves with
   * baseline/TC (see #toAbsoluteCopyNumber), this marker moves too. Drawn
   * on both the left and right edges of the plot (rather than a full-width
   * line) so it stays visible regardless of which part of the chromosome
   * is in view.
   */
  #plotBaselineReference() {
    this.#baselineRefGroup.selectAll("path").remove();

    const y =
      this.viewMode === "copyNumber"
        ? 2 * 2 ** this.baselineOffset
        : this.baselineOffset;
    const [dMin, dMax] = this.ratioYScale.domain();
    if (y < dMin || y > dMax) return;

    const py = this.ratioYScale(y);
    const plotWidth = this.width - this.margin.left - this.margin.right;
    this.#baselineRefGroup
      .append("path")
      .attr("class", "baseline-marker")
      .attr("d", `M 0,${py} L -6,${py - 3.5} L -6,${py + 3.5} Z`);
    this.#baselineRefGroup
      .append("path")
      .attr("class", "baseline-marker")
      .attr("d", `M ${plotWidth},${py} L ${plotWidth + 6},${py - 3.5} L ${plotWidth + 6},${py + 3.5} Z`);
  }

  /**
   * Thick, full-width reference line at the FIXED true absolute copy
   * number = 2 (diploid) position - the standard, un-hypothesized diploid
   * reference, always at the same row regardless of the current
   * baseline/ploidy hypothesis or TC (unlike the moving triangle markers
   * above). Styled thicker than the regular gridlines so it stands out as
   * a deliberate reference, not an incidental tick.
   */
  #plotDiploidReference() {
    this.#diploidRefGroup.selectAll("line").remove();

    const y = this.viewMode === "copyNumber" ? 2 : 0;
    const [dMin, dMax] = this.ratioYScale.domain();
    if (y < dMin || y > dMax) return;

    this.#diploidRefGroup
      .append("line")
      .attr("class", "gridline diploid-reference")
      .attr("x1", 0)
      .attr("x2", this.width - this.margin.left - this.margin.right)
      .attr("y1", this.ratioYScale(y))
      .attr("y2", this.ratioYScale(y));
  }

  #plotSegments() {
    const self = this;
    this.#segments
      .selectAll(".segment")
      .data(
        this.#data.callers[this.#activeCaller].segments.map((d) => {
          let ts = { ...d };
          ts.log2 = self.transformValue(ts.log2, true);
          ts.caller = self.activeCaller;
          if (self.equalDistance) {
            ts.start = self.getRatioIndex(ts.start);
            ts.end = self.getRatioIndex(ts.end);
          }
          return ts;
        }),
        function (d) {
          return `${d.caller}-${self.data.chromosome}-${d.start}-${d.end}`;
        }
      )
      .join(
        (enter) =>
          enter
            .append("path")
            .attr("class", "segment")
            .attr(
              "d",
              (d) =>
                `M${this.xScale(d.start)} ${this.ratioYScale(
                  d.log2
                )} L ${this.xScale(d.end)} ${this.ratioYScale(d.log2)}`
            )
            .attr("stroke-width", 2)
            // stroke-opacity 1 directly, not faded in from 0: a transition
            // scheduled during a fresh page's initial synchronous
            // construction can get stuck barely above 0 indefinitely
            // (confirmed via d3.active() still reporting it as running long
            // after its duration should have elapsed), leaving the segment
            // invisible until some later, unrelated update() call re-runs
            // this join.
            .attr("stroke-opacity", 1),
        (update) =>
          // Applied directly, not via .transition(): two update() calls
          // fired back-to-back (e.g. "Simulate purity", which auto-switches
          // view mode, immediately followed by "Round segments to integer")
          // can schedule overlapping transitions on the same element, and
          // the position can end up stuck at the first (unrounded/pre-
          // toggle) value instead of the latest one - same root cause as
          // the enter clause's stroke-opacity note above, extended to the
          // position itself since a stale position is misleading, not just
          // cosmetic.
          update
            .attr("stroke-opacity", 1)
            .attr(
              "d",
              (d) =>
                `M${this.xScale(d.start)} ${this.ratioYScale(
                  d.log2
                )} L ${this.xScale(d.end)} ${this.ratioYScale(d.log2)}`
            ),
        (exit) => exit.transition().attr("stroke-opacity", 0).remove()
      );
  }

  /**
   * Draw red edge-line + arrow + CN label for every visible segment whose
   * log2 ratio falls outside the currently visible y-axis range (the static
   * range from #staticYRange, after Y-zoom and padding are applied - see
   * #updateAxes). Only active when fitToData is OFF (static range mode).
   */
  #plotOutOfRangeIndicators() {
    if (this.#fitToData) {
      this.#outOfRangeGroup.selectAll(".oor-indicator").remove();
      return;
    }

    // Compare against the actual rendered domain (post-zoom, post-padding),
    // not the raw static range - otherwise a segment inside the visible
    // (zoomed and/or padded) view could still get flagged as out of range.
    const [staticYMin, staticYMax] = this.ratioYScale.domain();
    const [xMin, xMax] = this.xScale.domain();
    const plotWidth = this.width - this.margin.left - this.margin.right;
    const arrowSize = 6;
    const lineThickness = 3;

    const segments = this.#data.callers[this.#activeCaller].segments
      .filter((d) => {
        const callerRatios = this.#data.callers[this.#activeCaller].ratios;
        let count = 0;
        for (let i = 0; i < callerRatios.length; i++) {
          const r = callerRatios[i];
          if (r.start >= d.start && r.end <= d.end) {
            count++;
            if (count >= 11) break;
          }
          if (r.start > d.end) break;
        }
        if (count < 3) return false;
        if (count < 11) {
          const overlapsROI = this.#data.annotations?.some(
            (a) => a.start <= d.end && a.end >= d.start
          );
          if (!overlapsROI) return false;
        }
        return true;
      })
      .map((d) => {
        let ts = { ...d };
        ts.log2 = this.transformValue(ts.log2, true);
        if (this.equalDistance) {
          ts.start = this.getRatioIndex(ts.start);
          ts.end = this.getRatioIndex(ts.end);
        }
        return ts;
      })
      .filter((d) => d.end >= xMin && d.start <= xMax)
      .filter((d) => d.log2 < staticYMin || d.log2 > staticYMax);

    // X centre of the visible portion of a segment (clamped to plot bounds)
    const segCenterX = (d) => {
      const visStart = this.xScale(Math.max(d.start, xMin));
      const visEnd   = this.xScale(Math.min(d.end,   xMax));
      return Math.max(0, Math.min(plotWidth, (visStart + visEnd) / 2));
    };

    // Arrow polygon points: tip protrudes beyond the plot edge
    const arrowPoints = (d) => {
      const cx      = segCenterX(d);
      const isAbove = d.log2 > staticYMax;
      const edgeY   = isAbove ? 0 : this.plotHeight;
      const tipY    = isAbove ? -arrowSize * 1.5 : this.plotHeight + arrowSize * 1.5;
      return [
        [cx,              tipY ],
        [cx - arrowSize,  edgeY],
        [cx + arrowSize,  edgeY],
      ].map(p => p.join(",")).join(" ");
    };

    this.#outOfRangeGroup
      .selectAll(".oor-indicator")
      .data(
        segments,
        (d) => `${this.#activeCaller}-${this.data.chromosome}-${d.start}-${d.end}`
      )
      .join(
        (enter) => {
          const g = enter.append("g").attr("class", "oor-indicator");

          // Red line along the plot edge
          g.append("line")
            .attr("class", "oor-line")
            .attr("x1", (d) => Math.max(0, this.xScale(d.start)))
            .attr("x2", (d) => Math.min(plotWidth, this.xScale(d.end)))
            .attr("y1", (d) => d.log2 > staticYMax ? 0 : this.plotHeight)
            .attr("y2", (d) => d.log2 > staticYMax ? 0 : this.plotHeight)
            .attr("stroke", "red")
            .attr("stroke-width", lineThickness)
            .attr("stroke-linecap", "round");

          // Arrow pointing out of bounds
          g.append("polygon")
            .attr("class", "oor-arrow")
            .attr("points", arrowPoints)
            .attr("fill", "red");

          return g;
        },
        (update) => {
          update.select(".oor-line")
            .transition().duration(this.animationDuration)
            .attr("x1", (d) => Math.max(0, this.xScale(d.start)))
            .attr("x2", (d) => Math.min(plotWidth, this.xScale(d.end)))
            .attr("y1", (d) => d.log2 > staticYMax ? 0 : this.plotHeight)
            .attr("y2", (d) => d.log2 > staticYMax ? 0 : this.plotHeight);

          update.select(".oor-arrow")
            .transition().duration(this.animationDuration)
            .attr("points", arrowPoints);

          return update;
        },
        (exit) => exit.remove()
      );
  }

  #plotBAF() {
    let bafData;
    if (this.equalDistance) {
      bafData = this.#data.baf
        .map((p) => {
          let di = { ...p };
          const s = p.start !== undefined ? p.start : p.pos;
          const e = p.end !== undefined ? p.end : p.pos;
          di.start = this.getRatioIndex(s);
          di.end = this.getRatioIndex(e);
          if (di.end <= di.start) di.end = di.start + 1;
          
          if (di.baf !== undefined) di.baf = this.transformBAF(di.baf);
          if (di.baf_min !== undefined) di.baf_min = this.transformBAF(di.baf_min);
          if (di.baf_max !== undefined) di.baf_max = this.transformBAF(di.baf_max);
          
          return di;
        })
        .filter(
          (p) =>
            p.end >= this.xScale.domain()[0] && p.start <= this.xScale.domain()[1]
        );
    } else {
      const [x0, x1] = this.xScale.domain();
      bafData = this.#data.baf
        .filter((p) => {
          const pos = p.pos !== undefined ? p.pos : (p.start + p.end) / 2;
          const endPos = p.end !== undefined ? p.end : pos;
          const startPos = p.start !== undefined ? p.start : pos;
          return endPos >= x0 && startPos <= x1;
        })
        .map((p) => {
          let di = { ...p };
          di.baf = this.transformBAF(di.baf);
          if (di.baf_min !== undefined) di.baf_min = this.transformBAF(di.baf_min);
          if (di.baf_max !== undefined) di.baf_max = this.transformBAF(di.baf_max);
          return di;
        });
    }

    const isSummarized = bafData.length > MAX_POINTS && !this.#showAllData;
    if (isSummarized) {
      bafData = slidingPixelWindowBAF(bafData, this.xScale, this.equalDistance ? "start" : "pos");
    }

    // Draw BAF on Canvas as rectangles
    this.#ctx.save();
    this.#ctx.translate(this.margin.left, this.margin.top + this.plotHeight + this.margin.between);
    // Clip the canvas to prevent rectangles from spilling out of the plot area
    this.#ctx.beginPath();
    this.#ctx.rect(0, 0, this.width - this.margin.left - this.margin.right, this.plotHeight);
    this.#ctx.clip();
    this.#ctx.fillStyle = "#888";
    this.#ctx.globalAlpha = 1.0;

    this.#ctx.beginPath();
    bafData.forEach((d) => {
      if (!isSummarized || d.mean === undefined) {
        // Check if this is binned data (has baf_min/baf_max) or unbinned
        if (d.baf_min !== undefined && d.baf_max !== undefined) {
          // Binned data: draw as TWO rectangles (mirrored around 0.5)
          const xStart = Math.round(this.xScale(d.start !== undefined ? d.start : d.pos));
          const xEnd = Math.round(this.xScale(d.end !== undefined ? d.end : d.pos));
          
          const rawWidth = xEnd - xStart;
          const width = Math.max(3, rawWidth);
          const xAdjusted = rawWidth < 3 ? xStart - Math.floor((width - rawWidth) / 2) : xStart;
          
          // Draw upper rectangle (above 0.5)
          const bafMaxClamped = Math.min(1.0, d.baf_max);
          const bafMinClamped = Math.max(0.0, d.baf_min);
          const yMinUpper = Math.round(this.bafYScale(bafMaxClamped));
          const yMaxUpper = Math.round(this.bafYScale(bafMinClamped));
          const heightUpper = Math.max(3, yMaxUpper - yMinUpper);
          
          if (xAdjusted >= -width && xAdjusted <= this.width - this.margin.left - this.margin.right) {
            this.#ctx.fillRect(xAdjusted, yMinUpper, width, heightUpper);
          }
          
          // Draw lower rectangle (mirrored below 0.5)
          const baf_min_mirrored = Math.max(0.0, 1 - d.baf_max);  // Mirror around 0.5
          const baf_max_mirrored = Math.min(1.0, 1 - d.baf_min);
          const yMinLower = Math.round(this.bafYScale(baf_max_mirrored));
          const yMaxLower = Math.round(this.bafYScale(baf_min_mirrored));
          const heightLower = Math.max(3, yMaxLower - yMinLower);
          
          if (xAdjusted >= -width && xAdjusted <= this.width - this.margin.left - this.margin.right) {
            this.#ctx.fillRect(xAdjusted, yMinLower, width, heightLower);
          }
        } else {
          // Unbinned data: draw as square
          const rawX = this.xScale(this.equalDistance ? (d.start + d.end) / 2 : (d.pos !== undefined ? d.pos : (d.start + d.end) / 2));
          const rawY = this.bafYScale(Math.max(0.0, Math.min(1.0, d.baf)));
          
          const x = Math.round(rawX);
          const y = Math.round(rawY);
          
          if (x >= 0 && x <= this.width - this.margin.left - this.margin.right) {
            this.#ctx.moveTo(x + 1.2, y);
            this.#ctx.arc(x, y, 1.2, 0, 2 * Math.PI);
          }
        }
      }
    });
    this.#ctx.fill();
    this.#ctx.restore();

    // Use SVG only for summarized BAF data
    const svgData = isSummarized ? bafData.filter((d) => d.mean !== undefined) : [];

    this.#bafArea
      .selectAll(".data-point")
      .data(svgData, (d) => {
        return `${d.pos}-${d.start}-${d.end}:${d.mean < 0.5 ? "-" : "+"}`;
      })
      .join(
        (enter) => {
          let g = enter.append("g").attr("class", "data-point").attr("opacity", 0);

          g.append("rect")
            .attr("class", "variance-rect")
            .attr("x", (d) => this.xScale(d.start))
            .attr("y", (d) => this.bafYScale(Math.min(1, d.mean + d.sd)))
            .attr("width", (d) => this.xScale(d.end) - this.xScale(d.start))
            .attr("height", (d) => {
              const yTop = this.bafYScale(Math.min(1, d.mean + d.sd));
              const yBottom = this.bafYScale(Math.max(0, d.mean - d.sd));
              return Math.max(2, yBottom - yTop);
            })
            .attr("fill", "#888")
            .attr("opacity", 0.3);

          g.append("line")
            .attr("class", "mean-line")
            .attr("x1", (d) => this.xScale(d.start))
            .attr("x2", (d) => this.xScale(d.end))
            .attr("y1", (d) => this.bafYScale(d.mean))
            .attr("y2", (d) => this.bafYScale(d.mean))
            .attr("stroke", "#444")
            .attr("stroke-width", 2)
            .attr("opacity", 0.8);

          return g.transition().duration(this.animationDuration).attr("opacity", 1);
        },
        (update) => {
          update
            .selectAll(".variance-rect")
            .data((d) => [d])
            .transition()
            .duration(this.animationDuration)
            .attr("x", (d) => this.xScale(d.start))
            .attr("y", (d) => this.bafYScale(Math.min(1, d.mean + d.sd)))
            .attr("width", (d) => Math.max(2, this.xScale(d.end) - this.xScale(d.start)))
            .attr("height", (d) => {
              const yTop = this.bafYScale(Math.min(1, d.mean + d.sd));
              const yBottom = this.bafYScale(Math.max(0, d.mean - d.sd));
              return Math.max(2, yBottom - yTop);
            });

          update
            .selectAll(".mean-line")
            .data((d) => [d])
            .transition()
            .duration(this.animationDuration)
            .attr("x1", (d) => this.xScale(d.start))
            .attr("x2", (d) => Math.max(this.xScale(d.start) + 2, this.xScale(d.end)))
            .attr("y1", (d) => this.bafYScale(d.mean))
            .attr("y2", (d) => this.bafYScale(d.mean));

          return update;
        },
      );
  }

  #plotAnnotations() {
    let annotData = this.#data.annotations;
    if (this.#cancerGeneColoring) {
      // In coloring mode, we show everything from standard sources.
      annotData = annotData.filter((d) => {
        if (d.is_cancer_gene) {
          return d.role && this.#activeCancerGeneRoles.has(d.role);
        }
        return true;
      });
    } else {
      // If coloring is off, only show non-cancer genes (from standard sources)
      annotData = annotData.filter((d) => !d.is_cancer_gene);
    }

    annotData = annotData.map((d) => {
      let ad = { ...d };
      ad.is_in_cancer_gene_list = ad.is_in_cancer_gene_list !== undefined ? ad.is_in_cancer_gene_list : !!ad.color;
      if (this.equalDistance) {
        ad.start = this.getRatioIndex(d.start);
        ad.end = this.getRatioIndex(d.end);
      }
      return ad;
    });


    this.annotations
      .selectAll(".annotation")
      .data(annotData, (d) => [d.name, d.start, d.end])
      .join(
        (enter) => {
          return enter
            .append("g")
            .attr("class", "annotation")
            .attr("clip-path", "url(#annotation-clip)")
            .attr("opacity", 0)
            .on("click", (e, d) => {
              if (d.is_in_cancer_gene_list && this.#cancerGeneColoring && this.#geneMenu) {
                e.stopPropagation();
                const cbio = `https://www.cbioportal.org/results/cancerTypesSummary?cancer_study_list=laml_tcga_pan_can_atlas_2018%2Cacc_tcga_pan_can_atlas_2018%2Cblca_tcga_pan_can_atlas_2018%2Clgg_tcga_pan_can_atlas_2018%2Cbrca_tcga_pan_can_atlas_2018%2Ccesc_tcga_pan_can_atlas_2018%2Cchol_tcga_pan_can_atlas_2018%2Ccoadread_tcga_pan_can_atlas_2018%2Cdlbc_tcga_pan_can_atlas_2018%2Cesca_tcga_pan_can_atlas_2018%2Cgbm_tcga_pan_can_atlas_2018%2Chnsc_tcga_pan_can_atlas_2018%2Ckich_tcga_pan_can_atlas_2018%2Ckirc_tcga_pan_can_atlas_2018%2Ckirp_tcga_pan_can_atlas_2018%2Clihc_tcga_pan_can_atlas_2018%2Cluad_tcga_pan_can_atlas_2018%2Clusc_tcga_pan_can_atlas_2018%2Cmeso_tcga_pan_can_atlas_2018%2Cov_tcga_pan_can_atlas_2018%2Cpaad_tcga_pan_can_atlas_2018%2Cpcpg_tcga_pan_can_atlas_2018%2Cprad_tcga_pan_can_atlas_2018%2Csarc_tcga_pan_can_atlas_2018%2Cskcm_tcga_pan_can_atlas_2018%2Cstad_tcga_pan_can_atlas_2018%2Ctgct_tcga_pan_can_atlas_2018%2Cthym_tcga_pan_can_atlas_2018%2Cthca_tcga_pan_can_atlas_2018%2Cucs_tcga_pan_can_atlas_2018%2Cucec_tcga_pan_can_atlas_2018%2Cuvm_tcga_pan_can_atlas_2018&tab_index=tab_visualize&profileFilter=mutations%2Cgistic%2Cstructural_variants&case_set_id=all&Action=Submit&gene_list=${d.name}`;
                const onco = `https://www.oncokb.org/gene/${d.name}/somatic`;
                
                this.#geneMenu.html(`
                  <strong style="padding: 5px 15px; border-bottom: 1px solid #eee; margin-bottom: 5px;">${d.name}</strong>
                  <a href="${cbio}" target="_blank">🔍 cBioPortal</a>
                  <a href="${onco}" target="_blank">🧬 OncoKB</a>
                `);
                
                this.#geneMenu
                  .style("left", `${e.pageX + 10}px`)
                  .style("top", `${e.pageY + 10}px`)
                  .classed("hidden", false);
              }
            })
            .call((enter) =>
              enter
                .append("rect")
                .attr("class", "annotation-marker")
                .attr("x", (d) => this.xScale(d.start))
                .attr("width", (d) => this.xScale(d.end) - this.xScale(d.start))
                .attr(
                  "height",
                  this.height - this.margin.top - this.margin.bottom
                )
                .attr("stroke", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    const color = d.color;
                    if (color) return color;
                  }
                  return "#444";
                })
                .attr("stroke-width", 0.5)
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    const color = d.color;
                    if (color) return color;
                  }
                  return "#888";
                })
                .attr("fill-opacity", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    return 0.15;
                  }
                  return 0.05;
                })
                .attr("pointer-events", "none")
            )
            .call((enter) =>
              enter
                .append("rect")
                .attr("class", (d) => `annotation-label-background${d.is_in_cancer_gene_list && this.#cancerGeneColoring ? " clickable" : ""}`)
                .style("cursor", (d) => (d.is_in_cancer_gene_list && this.#cancerGeneColoring ? "pointer" : "default"))
                .style("pointer-events", "auto")
                .attr("x", (d) => {
                  let [labelWidth, _] = getTextDimensions(d.name, "0.8rem");
                  return (
                    this.xScale(d.start + (d.end - d.start) / 2) -
                    labelWidth / 2 -
                    5
                  );
                })
                .attr("y", (d) => {
                  let [_, labelHeight] = getTextDimensions(d.name, "0.8rem");
                  return (
                    this.plotHeight +
                    this.margin.between / 2 -
                    labelHeight / 2 -
                    2
                  );
                })
                .attr(
                  "width",
                  (d) => getTextDimensions(d.name, "0.8rem")[0] + 10
                )
                .attr(
                  "height",
                  (d) => getTextDimensions(d.name, "0.8rem")[1] + 4
                )
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.color) {
                    return d.color;
                  }
                  return "#EEE";
                })
                .attr("rx", 4)
            )
            .call((enter) =>
              enter
                .append("text")
                .attr("class", (d) => `annotation-label${d.is_in_cancer_gene_list && this.#cancerGeneColoring ? " clickable" : ""}`)
                .style("cursor", (d) => (d.is_in_cancer_gene_list && this.#cancerGeneColoring ? "pointer" : "default"))
                .style("pointer-events", "auto")
                .text((d) => d.name)
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    // Calculate luminance to determine text color
                    const hex = d.color.replace("#", "");
                    const r = parseInt(hex.substring(0, 2), 16);
                    const g = parseInt(hex.substring(2, 4), 16);
                    const b = parseInt(hex.substring(4, 6), 16);
                    const luminance = (0.299 * r + 0.587 * g + 0.114 * b) / 255;
                    return luminance > 0.5 ? "#000" : "#fff";
                  }
                  return "#000";
                })
                .attr("x", (d) => this.xScale(d.start + (d.end - d.start) / 2))
                .attr("y", this.plotHeight + this.margin.between / 2)
                .attr("text-anchor", "middle")
                .attr("dominant-baseline", "central")
            )
            .call((enter) =>
              enter
                .transition()
                .duration(this.animationDuration)
                .attr("opacity", 1)
            );
        },
        (update) => {
          update.selectAll(".annotation-label-background")
            .attr("class", (d) => `annotation-label-background${d.is_in_cancer_gene_list && this.#cancerGeneColoring ? " clickable" : ""}`)
            .style("cursor", (d) => (d.is_in_cancer_gene_list && this.#cancerGeneColoring ? "pointer" : "default"));

          update.selectAll(".annotation-label")
            .attr("class", (d) => `annotation-label${d.is_in_cancer_gene_list && this.#cancerGeneColoring ? " clickable" : ""}`)
            .style("cursor", (d) => (d.is_in_cancer_gene_list && this.#cancerGeneColoring ? "pointer" : "default"));

          return update
            .call((update) =>
              update
                .selectAll(".annotation-label")
                .transition()
                .duration(this.animationDuration)
                .attr("x", (d) => this.xScale(d.start + (d.end - d.start) / 2))
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    const hex = d.color.replace("#", "");
                    const r = parseInt(hex.substring(0, 2), 16);
                    const g = parseInt(hex.substring(2, 4), 16);
                    const b = parseInt(hex.substring(4, 6), 16);
                    const luminance = (0.299 * r + 0.587 * g + 0.114 * b) / 255;
                    return luminance > 0.5 ? "#000" : "#fff";
                  }
                  return "#000";
                })
            )
            .call((update) =>
              update
                .selectAll(".annotation-label-background")
                .transition()
                .duration(this.animationDuration)
                .attr("x", (d) => {
                  let [labelWidth, _] = getTextDimensions(d.name, "0.8rem");
                  return (
                    this.xScale(d.start + (d.end - d.start) / 2) -
                    labelWidth / 2 -
                    5
                  );
                })
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    return d.color;
                  }
                  return "#EEE";
                })
            )
            .call((update) =>
              update
                .selectAll(".annotation-marker")
                .transition()
                .duration(this.animationDuration)
                .attr("x", (d) => this.xScale(d.start))
                .attr("width", (d) => this.xScale(d.end) - this.xScale(d.start))
                .attr("stroke", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    const color = d.color;
                    if (color) return color;
                  }
                  return "#444";
                })
                .attr("fill", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    const color = d.color;
                    if (color) return color;
                  }
                  return "#888";
                })
                .attr("fill-opacity", (d) => {
                  if (this.#cancerGeneColoring && d.role && this.#activeCancerGeneRoles.has(d.role)) {
                    return 0.15;
                  }
                  return 0.05;
                })
            )
            .call((update) =>
              update
                .transition()
                .duration(this.animationDuration)
                .attr("opacity", 1)
            );
        },
        (exit) => {
          return exit
            .transition()
            .duration(this.animationDuration)
            .attr("opacity", 0)
            .remove();
        }
      );
  }

  // Somatic small variants as small triangles at the bottom of the gap between
  // the log2 ratio and BAF panels, below the gene labels and the out-of-range
  // arrows. Hover shows gene, protein change, position and VAF.
  #plotSomaticVariants() {
    let variants = [];
    if (this.#showSomaticVariants && this.#data.somatic_variants) {
      variants = this.#data.somatic_variants.filter(
        (d) => this.#somaticVariantsAllGenes || d.highlighted_gene || this.#data.has_highlighted_genes === false
      );
    }

    const markerSize = 11;
    const y = this.plotHeight + this.margin.between - markerSize - 1;
    const x = (d) => this.xScale(this.equalDistance ? this.getRatioIndex(d.pos) : d.pos);
    const title = (d) => `${d.gene} ${d.change} · ${this.#data.chromosome}:${d.pos} · VAF ${d.af.toFixed(2)}`;
    const path = (d) => {
      const cx = x(d);
      return `M${cx},${y} L${cx - markerSize / 2},${y + markerSize} L${cx + markerSize / 2},${y + markerSize} Z`;
    };

    this.#somaticVariantGroup
      .selectAll(".somatic-variant")
      .data(variants, (d) => [d.pos, d.gene, d.change])
      .join(
        (enter) =>
          enter
            .append("path")
            .attr("class", "somatic-variant")
            .attr("d", path)
            .call((e) =>
              e
                .append("title")
                .text(title)
            ),
        (update) =>
          update
            .call((u) => u.select("title").text(title))
            .transition()
            .duration(this.animationDuration)
            .attr("d", path),
        (exit) => exit.remove()
      );
  }

  #setupCanvas() {
    const container = this.element.parentNode;
    this.#canvas = document.createElement("canvas");
    this.#canvas.className = "plot-canvas print-visible";
    container.appendChild(this.#canvas);
    this.#ctx = this.#canvas.getContext("2d");

    // Handle high-DPI displays
    const dpr = window.devicePixelRatio || 1;
    this.#canvas.width = this.width * dpr;
    this.#canvas.height = this.height * dpr;
    if (this.widePlotWidth) {
      this.#canvas.style.width = this.width + "px";
    } else {
      this.#canvas.style.width = "100%";
    }
    this.#canvas.style.height = "auto";
    this.#ctx.scale(dpr, dpr);
  }

  #clearCanvas() {
    this.#ctx.clearRect(0, 0, this.width, this.height);
  }

  #drawAxes() {
    this.svg.selectAll(".y-axis").remove();
    // Ratio/CN axes are not transitioned here: the constructor calls
    // update() (-> #updateAxes(), also non-transitioned) immediately after
    // #drawAxes() runs, and a deferred transition racing an immediate
    // re-render on the same elements produced duplicate/overlapping ticks
    // on first load (the transition's own enter selection applying on a
    // later frame, after the immediate call had already populated ticks).
    this.svg
      .insert("g", "#lr-area-clip")
      .attr("transform", `translate(${this.margin.left},${this.margin.top})`)
      .attr("class", "y-axis primary-y-axis ratio-y-axis")
      .call(this.ratioYAxis);
    this.svg
      .insert("g", "#lr-area-clip")
      .attr(
        "transform",
        `translate(${this.width - this.margin.right},${this.margin.top})`
      )
      .attr("class", "y-axis secondary-y-axis cn-y-axis")
      .call(this.cnYAxis);
    this.svg
      .insert("g", "#lr-area-clip")
      .attr(
        "transform",
        `translate(${this.margin.left},${this.margin.top + this.plotHeight + this.margin.between
        })`
      )
      .attr("class", "y-axis primary-y-axis baf-y-axis")
      .transition()
      .duration(this.animationDuration)
      .call(this.bafYAxis);
    this.svg
      .insert("g", "#lr-area-clip")
      .attr(
        "transform",
        `translate(${this.width - this.margin.right},${this.margin.top + this.plotHeight + this.margin.between
        })`
      )
      .attr("class", "y-axis secondary-y-axis baf-y-axis-right")
      .transition()
      .duration(this.animationDuration)
      .call(this.bafYAxisRight);

    this.svg.select(".x-axis").remove();
    this.svg
      .insert("g", "#lr-area-clip")
      .attr(
        "transform",
        `translate(${this.margin.left},${this.height - this.margin.bottom})`
      )
      .attr("class", "x-axis")
      .transition()
      .duration(this.animationDuration)
      .call(this.xAxis);
  }

  #setLabels() {
    this.svg
      .append("text")
      .attr("transform", `translate(${this.width / 2},${this.height})`)
      .attr("class", "x-label")
      .text(this.data.label)
      .attr("text-anchor", "middle")
      // Sit the bottom of the text, not its baseline, on the SVG's bottom
      // edge so descenders (p, y, g) aren't clipped.
      .attr("dominant-baseline", "text-after-edge");

    this.svg
      .append("text")
      .attr(
        "transform",
        `translate(0,${this.margin.top + this.plotHeight / 2}) rotate(-90)`
      )
      .attr("id", "primary-y-label")
      .attr("class", "y-label")
      .text(this.viewMode === "copyNumber" ? "Copy number" : "log2 ratio")
      .attr("text-anchor", "middle")
      .attr("dominant-baseline", "text-before-edge");

    this.svg
      .append("text")
      .attr(
        "transform",
        `translate(${this.width},${this.margin.top + this.plotHeight / 2
        }) rotate(90)`
      )
      .attr("class", "y-label cn-y-label")
      .text("Copy number")
      .attr("text-anchor", "middle")
      .attr("dominant-baseline", "text-before-edge");

    this.svg
      .append("text")
      .attr(
        "transform",
        `translate(0,${this.height - this.margin.bottom - this.plotHeight / 2
        }) rotate(-90)`
      )
      .attr("class", "y-label")
      .text("BAF")
      .attr("text-anchor", "middle")
      .attr("dominant-baseline", "text-before-edge");

    this.svg
      .append("text")
      .attr(
        "transform",
        `translate(${this.width},${this.height - this.margin.bottom - this.plotHeight / 2
        }) rotate(90)`
      )
      .attr("class", "y-label")
      .text("BAF")
      .attr("text-anchor", "middle")
      .attr("dominant-baseline", "text-before-edge");
  }

  initialiseMousetrap() {
    let isDragging = false;
    const mouseTrap = this.#plotArea
      .append("g")
      .attr("class", "mousetrap-container");
    mouseTrap
      .append("g")
      .attr("id", "lr-mousetrap")
      .append("rect")
      .attr("class", "mousetrap")
      .attr("width", this.width - this.margin.left - this.margin.right)
      .attr("height", this.plotHeight)
      .attr("fill", "none")
      .attr("pointer-events", "all");
    mouseTrap
      .append("g")
      .attr("transform", `translate(0,${this.plotHeight})`)
      .attr("id", "zoom-mousetrap")
      .append("rect")
      .attr("class", "mousetrap")
      .attr("width", this.width - this.margin.left - this.margin.right)
      .attr("height", this.margin.between)
      .attr("fill", "none")
      .attr("pointer-events", "all");
    mouseTrap
      .append("g")
      .attr(
        "transform",
        `translate(0,${this.plotHeight + this.margin.between})`
      )
      .attr("id", "baf-mousetrap")
      .append("rect")
      .attr("class", "mousetrap")
      .attr("width", this.width - this.margin.left - this.margin.right)
      .attr("height", this.plotHeight)
      .attr("fill", "none")
      .attr("pointer-events", "all");

    mouseTrap.select("#lr-mousetrap").on("mouseenter mousemove", (e) => {
      if (isDragging) {
        return;
      }
      let pos = d3.pointer(e);
      ratioCursor.set(pos[1]);
      positionCursor.set(pos[0]);
    });

    mouseTrap.select("#zoom-mousetrap").on("mouseenter mousemove", (e) => {
      let pos = d3.pointer(e);
      positionCursor.set(pos[0]);
    });

    mouseTrap.select("#baf-mousetrap").on("mouseenter mousemove", (e) => {
      if (isDragging) {
        return;
      }
      let pos = d3.pointer(e);
      bafCursor.set(pos[1]);
      positionCursor.set(pos[0]);
    });

    // Where the zooming elements are drawn
    const zoomLayer = mouseTrap.append("g").lower().attr("id", "zoom-layer");

    // Handle zooming
    mouseTrap
      .selectAll(".mousetrap")
      .on("mouseleave", () => {
        positionCursor.hide();
        ratioCursor.hide();
        bafCursor.hide();
      })
      .call(
        d3
          .drag()
          .on("start", (e) => {
            isDragging = true;
            zoomLayer
              .append("rect")
              .attr("id", "zoom-region")
              .attr("x", e.x)
              .attr(
                "height",
                this.height - this.margin.bottom - this.margin.top
              )
              .attr("stroke-width", 0)
              .attr("fill-opacity", 0.1)
              .attr("pointer-events", "none");
            ratioCursor.hide();
            bafCursor.hide();
          })
          .on("drag", (e) => {
            const leftBound = Math.min(e.x, e.subject.x);
            let width = Math.abs(Math.max(0, e.x) - e.subject.x);

            if (leftBound + width > this.xScale.range()[1]) {
              width = this.xScale.range()[1] - leftBound;
            }

            const genomeWidth =
              this.xScale.invert(Math.max(e.x, e.subject.x)) -
              this.xScale.invert(leftBound);

            const zoomRegion = zoomLayer
              .select("#zoom-region")
              .attr("x", Math.max(0, Math.min(e.x, e.subject.x)))
              .attr("width", width);

            if (genomeWidth < this.#effectiveMinZoomRange) {
              zoomRegion.attr("fill", "red");
            } else {
              zoomRegion.attr("fill", "#333");
            }

            positionCursor.set(e.x);
          })
          .on("end", (e) => {
            zoomLayer.select("#zoom-region").remove();
            const xMin = Math.max(0, Math.min(e.x, e.subject.x));
            const xMax = Math.min(
              this.xScale.range()[1],
              Math.max(e.x, e.subject.x)
            );
            isDragging = false;
            if (xMax - xMin < 3) {
              return;
            }
            this.zoomTo(this.xScale.invert(xMin), this.xScale.invert(xMax));
            this.update();
          })
      )
      .on("wheel", (e) => {
        e.preventDefault();

        if (!this.#isZooming) {
            this.#isZooming = true;
            this.#animationDurationOriginal = this.animationDuration;
            this.animationDuration = 0;
        }

        const zoomFactor = 0.1;
        const direction = e.deltaY > 0 ? 1 : -1; // deltaY > 0 is scroll down (zoom out)
        const factor = 1 + direction * zoomFactor;

        const [xMin, xMax] = this.xScale.domain();
        const width = xMax - xMin;

        if (!isFinite(width) || width <= 0) {
          return;
        }

        const [mouseX, _] = d3.pointer(e);
        const mouseGenomePos = this.xScale.invert(mouseX);

        let newWidth = width * factor;

        // Ensure newWidth is valid
        if (!isFinite(newWidth) || newWidth <= 0) {
          return;
        }

        // Limit zoom out to max length
        if (newWidth > this.length) {
          newWidth = this.length;
        }

        // Limit zoom in to the effective minimum (unit-appropriate for the
        // current mode - see #effectiveMinZoomRange).
        if (newWidth < this.#effectiveMinZoomRange) {
          newWidth = this.#effectiveMinZoomRange;
        }

        // Calculate new xMin centered on mouse position
        const ratio = width > 0 ? (mouseGenomePos - xMin) / width : 0.5;
        let newXMin = mouseGenomePos - ratio * newWidth;
        let newXMax = newXMin + newWidth;

        // Handle boundary constraints
        if (newXMin < 0) {
          newXMin = 0;
          newXMax = newWidth;
        }
        if (newXMax > this.length) {
          newXMax = this.length;
          newXMin = newXMax - newWidth;
        }

        this.zoomTo(newXMin, newXMax);
        
        if (this.#animationFrameId) {
            cancelAnimationFrame(this.#animationFrameId);
        }

        this.#animationFrameId = requestAnimationFrame(() => {
            this.update();
            this.#animationFrameId = null;
        });

        // Use a timeout to detect when zooming stops
        if (this.#zoomEndTimeout) {
            clearTimeout(this.#zoomEndTimeout);
        }
        this.#zoomEndTimeout = setTimeout(() => {
            this.#isZooming = false;
            this.animationDuration = this.#animationDurationOriginal;
            // Final update to ensure everything is settled
            this.update();
            this.#zoomEndTimeout = null;
        }, 150);
      }, { passive: false })
      .on("click", (e) => {
        isDragging = false;
        const [xMin, xMax] = this.xScale.domain();
        if (xMax - xMin !== this.length) {
          this.resetZoom();
          this.update();
        }
        const pos = d3.pointer(e);
        positionCursor.set(pos[0]);
        if (e.target.parentElement.id === "lr-mousetrap") {
          ratioCursor.set(pos[1]);
        } else if (e.target.parentElement.id == "baf-mousetrap") {
          bafCursor.set(pos[1]);
        }
      });

    const positionCursor = new XCursor({
      element: mouseTrap,
      height: this.plotHeight * 2 + this.margin.between,
      xScale: this.xScale,
      format: (v) =>
        this.equalDistance
          ? `${this.#formatMb(this.#positionAtIndex(v))} Mb`
          : Math.floor(v).toLocaleString(),
    });

    const ratioCursor = new YCursor({
      element: mouseTrap.select("#lr-mousetrap"),
      width: this.width - this.margin.left - this.margin.right,
      yScale: this.ratioYScale,
      // In copy-number view cnYAxis is repurposed to mirror ratioYScale
      // (a log scale can't represent CN=0), so the hover readout must
      // follow the same scale, or invert() on cnYScale's invalid domain
      // returns NaN.
      secondaryYScale: {
        invert: (y) =>
          (this.viewMode === "copyNumber" ? this.ratioYScale : this.cnYScale).invert(y),
      },
    });

    const bafCursor = new YCursor({
      element: mouseTrap.select("#baf-mousetrap"),
      width: this.width - this.margin.left - this.margin.right,
      yScale: this.bafYScale,
    });
  }

  // The default ("static", non-fit-to-data) view window. Since data moves
  // with baselineOffset (see #toAbsoluteCopyNumber - psi = 2*2^baselineOffset
  // is now the "no observed deviation" reference point instead of always 2),
  // this window has to shift/scale with it too, or it would stay centered on
  // the old, no-longer-relevant baseline=0 reference and flag most segments
  // as out of range as soon as a non-zero baseline is set.
  #staticYRange() {
    if (this.viewMode === "copyNumber") {
      const psi = 2 * 2 ** this.baselineOffset;
      return [0, CN_VIEW_Y_MAX * (psi / 2)];
    }
    const shift = this.baselineOffset;
    return this.simulatePurity ? [MIN_LOG2_RATIO + shift, 2 + shift] : [-2 + shift, 2 + shift];
  }

  #updateAxes() {
    const [staticYMin, staticYMax] = this.#staticYRange();
    // Re-clamped fresh on every render (not just when setYZoom is called),
    // since a stored zoom factor from one view mode's more permissive
    // ceiling could otherwise carry over unclamped after switching to the
    // other view mode (e.g. via the view-mode radio buttons, which don't go
    // through setYZoom at all).
    const effectiveYZoomFactor = Math.min(
      this.yZoomFactor,
      maxYZoomFactorFor(this.viewMode === "copyNumber")
    );

    const [xMin, xMax] = this.zoomRange;
    let yMin, yMax;

    this.xScale.domain([0, this.length]);

    if (xMin > 0 || xMax < this.length) {
      this.xScale.domain([Math.max(xMin, 0), Math.min(xMax, this.length)]);

      let yValues = [];
      if (this.equalDistance) {
        yValues = this.#data.callers[this.#activeCaller].ratios.slice(
          Math.max(Math.floor(xMin), 0),
          Math.min(Math.ceil(xMax), this.length)
        );
      } else {
        yValues = this.#data.callers[this.#activeCaller].ratios.filter(
          (d) => d.start > xMin && d.start < xMax
        );
      }

      if (yValues.length === 0) {
        yMin = staticYMin;
        yMax = staticYMax;
      } else {
        const transformedValues = yValues
          .map((d) => this.transformValue(d.log2))
          .filter((v) => !isNaN(v) && isFinite(v));
        
        if (transformedValues.length === 0) {
          yMin = staticYMin;
          yMax = staticYMax;
        } else {
          yMin = transformedValues[0];
          yMax = transformedValues[0];
          for (let i = 1; i < transformedValues.length; i++) {
            if (transformedValues[i] < yMin) yMin = transformedValues[i];
            if (transformedValues[i] > yMax) yMax = transformedValues[i];
          }
        }
      }
    } else {
      const transformedRatios = this.#data.callers[this.#activeCaller].ratios
        .map((d) => this.transformValue(d.log2))
        .filter((v) => !isNaN(v) && isFinite(v));
        
      const transformedSegments = this.#data.callers[this.#activeCaller].segments
        .map((d) => this.transformValue(d.log2, true))
        .filter((v) => !isNaN(v) && isFinite(v));

      const transformedValues = [...transformedRatios, ...transformedSegments];

      if (transformedValues.length === 0) {
        yMin = staticYMin;
        yMax = staticYMax;
      } else {
        yMin = transformedValues[0];
        yMax = transformedValues[0];
        for (let i = 1; i < transformedValues.length; i++) {
          if (transformedValues[i] < yMin) yMin = transformedValues[i];
          if (transformedValues[i] > yMax) yMax = transformedValues[i];
        }
      }
    }

    // Protection: Ensure yMin and yMax are valid numbers
    if (isNaN(yMin) || !isFinite(yMin)) yMin = staticYMin;
    if (isNaN(yMax) || !isFinite(yMax)) yMax = staticYMax;

    if (this.fitToData) {
      this.dispatchEvent(
        new CustomEvent("zoom", {
          detail: { dataOutsideRange: false },
        })
      );
      // Enforce a minimum range of 1.0 to avoid extreme zooms on flat data
      if (yMax - yMin < 1.0) {
          const mid = (yMin + yMax) / 2;
          yMin = mid - 0.5;
          yMax = mid + 0.5;
      }
      // Y-axis zoom: narrow/widen around whatever center the fit-to-data
      // logic above already picked.
      [yMin, yMax] = zoomYDomain(yMin, yMax, effectiveYZoomFactor, this.viewMode === "copyNumber");

      const padding = (yMax - yMin) * 0.05;
      this.ratioYScale.domain([yMin - padding, yMax + padding]);
      // cnFromRatio converts the (already psi-adjusted) log2 domain into
      // absolute copy number terms, so this correctly reflects the current
      // baseline/TC hypothesis too.
      this.cnYScale.domain(
        this.viewMode === "copyNumber"
          ? [yMin - padding, yMax + padding]
          : [cnFromRatio(yMin - padding), cnFromRatio(yMax + padding)]
      );
    } else {
      this.dispatchEvent(
        new CustomEvent("zoom", {
          detail: { dataOutsideRange: yMin < staticYMin || yMax > staticYMax },
        })
      );
      // Y-axis zoom: narrow/widen around the static range's own center. The
      // dataOutsideRange check above intentionally still compares against the
      // unzoomed static range - that warning is about the natural default
      // view, independent of the user's manual Y-zoom choice.
      const [zoomedYMin, zoomedYMax] = zoomYDomain(
        staticYMin,
        staticYMax,
        effectiveYZoomFactor,
        this.viewMode === "copyNumber"
      );

      const padding = (zoomedYMax - zoomedYMin) * 0.05;
      this.ratioYScale.domain([zoomedYMin - padding, zoomedYMax + padding]);
      this.cnYScale.domain(
        this.viewMode === "copyNumber"
          ? [zoomedYMin - padding, zoomedYMax + padding]
          : [cnFromRatio(zoomedYMin - padding), cnFromRatio(zoomedYMax + padding)]
      );
    }

    this.svg
      .transition()
      .select(".x-axis")
      .duration(this.animationDuration)
      .call(this.xAxis);
    // Ratio/CN axes are not transitioned: setSimulatePurity(true) and
    // setViewMode("copyNumber") are triggered back-to-back (checking
    // "Simulate purity" defaults to Copy number view), and a second
    // transition scheduled before the first has started can interrupt it
    // before its tick join ever applies, leaving stale ticks on screen.
    this.svg.select(".ratio-y-axis").call(this.ratioYAxis);
    this.svg.select(".cn-y-axis").call(this.cnYAxis);

    this.svg.selectAll(".gridline").remove();
    if (!(this.viewMode === "log2" && this.simulatePurity && this.roundSegmentsToInteger)) {
      // The FIXED true-diploid position (raw log2 = 0 / raw copy number = 2)
      // is marked separately by #plotDiploidReference()'s dedicated line,
      // not by highlighting a gridline here.
      this.svg
        .selectAll(".ratio-y-axis .tick")
        .lower()
        .append("line")
        .attr("class", "gridline")
        .attr("x2", this.xScale.range()[1]);

      this.svg
        .selectAll(".baf-y-axis .tick")
        .lower()
        .append("line")
        .attr("class", (d) => {
          // Unrelated to the ploidy baseline - just a subtle highlight for
          // the BAF axis's own zero position.
          return d == 0 ? "gridline baf-zero-line" : "gridline";
        })
        .attr("x2", this.xScale.range()[1]);
    }

    this.svg
      .select(".x-label")
      .text(
        this.equalDistance
          ? `${this.#data.label} – position (Mb), data points evenly spaced`
          : this.#data.label
      );
  }

  getZoomRange() {
    return this.zoomRange;
  }

  zoomTo(start, end) {
    const minRange = this.#effectiveMinZoomRange;
    if (end - start < minRange) {
      // Pad out symmetrically around the requested region's center instead
      // of rejecting the zoom outright, so a narrow segment (e.g. from the
      // results table's "view" link) still gets shown with some context
      // rather than not zooming at all.
      const mid = (start + end) / 2;
      start = mid - minRange / 2;
      end = mid + minRange / 2;
      this.dispatchEvent(new CustomEvent("max-zoom-reached", {}));
    }
    // Clamp to the chromosome's bounds unconditionally - not just for the
    // minimum-zoom case above - since context padding (applied by callers
    // such as setData() before reaching here) can also push a region past
    // either edge even when it's already wider than the minimum.
    if (start < 0) {
      end -= start;
      start = 0;
    }
    if (end > this.length) {
      start -= end - this.length;
      end = this.length;
    }
    start = Math.max(0, start);
    end = Math.min(this.length, end);
    this.zoomRange = [start, end];
    this.xScale.domain(this.zoomRange);
  }

  resetZoom() {
    this.zoomRange = [0, this.length];
    this.xScale.domain(this.zoomRange);
  }

  setYZoom(factor) {
    this.yZoomFactor = Math.min(
      maxYZoomFactorFor(this.viewMode === "copyNumber"),
      Math.max(MIN_Y_ZOOM_FACTOR, factor)
    );
    this.update();
  }

  resetYZoom() {
    this.setYZoom(1);
  }

  setBaselineOffset(dy) {
    this.baselineOffset = dy;
    this.update();
  }

  get showSomaticVariants() {
    return this.#showSomaticVariants;
  }

  set showSomaticVariants(value) {
    this.#showSomaticVariants = value;
    this.update();
  }

  get somaticVariantsAllGenes() {
    return this.#somaticVariantsAllGenes;
  }

  set somaticVariantsAllGenes(value) {
    this.#somaticVariantsAllGenes = value;
    this.update();
  }

  get cancerGeneColoring() {
    return this.#cancerGeneColoring;
  }

  set cancerGeneColoring(value) {
    this.#cancerGeneColoring = value;
    this.update();
  }

  get activeCancerGeneRoles() {
    return this.#activeCancerGeneRoles;
  }

  set activeCancerGeneRoles(roles) {
    if (Array.isArray(roles)) {
      this.#activeCancerGeneRoles = new Set(roles);
    } else {
      this.#activeCancerGeneRoles = roles;
    }
    this.update();
  }

  update() {
    // Clear highlights when chromosome changes or plot updates
    this.#plotArea.selectAll(".highlight-region").remove();
    this.#bafArea.selectAll(".highlight-region").remove();
    this.#clearCanvas();

    this.#updateAxes();
    this.#plotIntegerGridlines();
    this.#plotBaselineReference();
    this.#plotDiploidReference();
    this.#plotRatios();
    this.#plotSegments();
    this.#plotOutOfRangeIndicators();
    this.#plotBAF();
    this.#plotAnnotations();
    this.#plotSomaticVariants();
    this.#plotCytobands();

    this.#drawHighlights();
    return this;
  }

  highlightRegions(regions) {
    // regions: Array of {start, end, name, chromosome}
    this.#highlightedRegions = regions;
    this.#drawHighlights();
  }

  // Deprecated single version for backward compat if needed, or just remove
  highlightRegion(start, end, name, chromosome) {
      this.highlightRegions([{start, end, name, chromosome}]);
  }

  #drawHighlights() {
    // Clear existing highlights
    this.#plotArea.selectAll(".highlight-region").remove();
    this.#bafArea.selectAll(".highlight-region").remove();

    if (!this.#highlightedRegions) return;

    this.#highlightedRegions.forEach(region => {
        if (region.chromosome === this.#data.chromosome) {
            this.#drawHighlightSingle(region.start, region.end, region.name);
        }
    });
  }

  #drawHighlightSingle(start, end, name) {
    // Determine coordinates based on view mode (equal distance vs genomic)
    let xStart, xEnd;
    let s = start;
    let e = end;
    if (this.equalDistance) {
      s = this.getRatioIndex(s);
      e = this.getRatioIndex(e);
    }
    xStart = this.xScale(s);
    xEnd = this.xScale(e);

    // If region is too small, make it visible (min 2px)
    if (xEnd - xStart < 2) {
      const mid = (xStart + xEnd) / 2;
      xStart = mid - 1;
      xEnd = mid + 1;
    }

    const drawHighlight = (parentGroup, height) => {
      const g = parentGroup.append("g")
        .attr("class", "highlight-region");

      g.append("rect")
        .attr("x", xStart)
        .attr("y", 0)
        .attr("width", xEnd - xStart)
        .attr("height", height)
        .attr("fill", "red")
        .attr("stroke", "red")
        .attr("stroke-width", 1)
        .attr("opacity", 0)
        .transition()
        .duration(300)
        .attr("opacity", 0.2);
        
      g.append("title").text(name); // Add tooltip for name

      const center = (xStart + xEnd) / 2;
      const [labelWidth, labelHeight] = getTextDimensions(name, "0.8rem");

      // Background rectangle matching ROI style
      g.append("rect")
        .attr("x", center - labelWidth / 2 - 5)
        .attr("y", this.plotHeight + this.margin.between / 2 - labelHeight / 2 - 2)
        .attr("width", labelWidth + 10)
        .attr("height", labelHeight + 4)
        .attr("fill", "#EEE")
        .attr("rx", 4)
        .style("pointer-events", "none");

      // Text label matching ROI style but red
      g.append("text")
        .attr("x", center)
        .attr("y", this.plotHeight + this.margin.between / 2)
        .attr("text-anchor", "middle")
        .attr("dominant-baseline", "central")
        .attr("fill", "red")
        .style("pointer-events", "none")
        .text(name);

      return g;
    };

    drawHighlight(this.#plotArea, this.plotHeight);
    if (this.#bafArea) {
         drawHighlight(this.#bafArea, this.plotHeight);
    }
  }

}
