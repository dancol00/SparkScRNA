package distributed

import org.apache.spark.rdd.RDD
import org.apache.spark.mllib.linalg.{Vector, Vectors}


object HighlyVariableGenes {
  // scanpy flavor="seurat" HVG selection, as used by the old pipeline
  // (old_pipeline/scanpy_test/scanpy_wf.py). The input matrix is
  // log1p-normalized; following scanpy, statistics are computed on
  // expm1(matrix) (the normalized counts): per gene the dispersion is
  // log(variance / mean) (logVMR), genes are binned into n_bins equal-width
  // bins over log1p(mean), and the dispersion is z-score normalized within
  // each bin. With top_k > 0 (n_top_genes in scanpy) the mean/dispersion
  // cutoffs are ignored and selection is purely by normalized dispersion.
  // Returns the selected gene indices in ascending gene order, matching
  // scanpy's column subset (adata[:, highly_variable]).
  def fit(matrix: RDD[Vector], rows: Long, n_bins: Int, top_k: Int) : List[Int] = {
    val counts = matrix.map(v => Vectors.dense(v.toArray.map(math.expm1)))
    val means = genes_mean(counts, rows)
    val variance = genes_variance(counts, means, rows)
    val disp = dispersion(variance, means).toArray
    val bins = bin(Vectors.dense(means.toArray.map(math.log1p)), n_bins)
    val norm_disps = new Array[Double](means.size)
    bins.foreach(bin => {
      val d = bin_dispersion_mean(bin, disp)
      val std = bin_std(bin, disp, d)
      bin_normalized_dispersions(bin, disp, d, std)
        .foreach{case (i, v) => norm_disps(i) = v}
    })
    rank_genes(norm_disps, top_k)
  }

  def genes_mean(matrix: RDD[Vector], len: Long) : Vector = {
    // len is the number of rows
    val means = matrix.reduce{case (a, b) =>
      Vectors.dense(a.toArray.zip(b.toArray).map{case (x, y) => x + y})
    }
    Vectors.dense(means.toArray.map(_ / len.toDouble))
  }

  def genes_variance(matrix: RDD[Vector], means: Vector, len: Long) : Vector = {
    // Sample variance: mean of (v - mean(v)) squared with an n - 1 denominator
    // (the R convention, as in scanpy's _get_mean_var).
    val mean_values = means.toArray
    val variance = matrix
      .map(b => {
        val b_values = b.toArray
        Vectors.dense(b_values.zipWithIndex.map{case (v, i) =>
          val diff = v - mean_values(i)
          diff * diff
        })
      })
      .reduce{case (a, b) =>
        Vectors.dense(a.toArray.zip(b.toArray).map{case (x, y) => x + y})
      }
    val denom = math.max(len - 1, 1).toDouble
    Vectors.dense(variance.toArray.map(_ / denom))
  }

  def dispersion(variance: Vector, means: Vector) : Vector = {
    // logVMR = log(variance / mean). A zero mean is clipped to a small value;
    // a zero dispersion (constant gene) becomes NaN.
    Vectors.dense(variance.toArray.zip(means.toArray).map{case (v, m) =>
      val mu = if (m == 0.0) 1e-12 else m
      val d = v / mu
      if (d == 0.0) Double.NaN else math.log(d)
    })
  }

  def bin(means: Vector, n_bins: Int) : List[List[Int]] = {
    // Equal-width bins over [min, max], as pandas.cut: a value on a bin edge
    // belongs to the bin on its right, and min goes to bin 0.
    val mean_values = means.toArray
    val min_v = mean_values.min
    val max_v = mean_values.max
    val bin_range = (max_v - min_v) / n_bins.toDouble
    mean_values.indices
      .groupBy(i =>
        if (bin_range == 0.0) 0
        else math.min(n_bins - 1, ((mean_values(i) - min_v) / bin_range).toInt))
      .toList
      .sortBy(_._1)
      .map(_._2.toList)
  }

  def bin_dispersion_mean(bin: List[Int], dispersions: Array[Double]): Double = {
    val vals = bin.map(dispersions(_)).filterNot(_.isNaN)
    if (vals.isEmpty) Double.NaN else vals.sum / vals.length
  }

  def bin_std(bin: List[Int], dispersions: Array[Double], mean: Double): Double = {
    // Sample standard deviation of the bin dispersions (n - 1 denominator);
    // NaN when the bin has fewer than two finite dispersions
    val vals = bin.map(dispersions(_)).filterNot(_.isNaN)
    if (vals.length < 2) Double.NaN
    else math.sqrt(vals.map(v => math.pow(v - mean, 2)).sum / (vals.length - 1))
  }

  def bin_normalized_dispersions(bin: List[Int], dispersions: Array[Double], disp_mean_bin: Double, std_bin: Double) : List[(Int, Double)] = {
    // Keep the gene index together with its normalized dispersion. A bin with a
    // single finite dispersion has undefined std; as in Seurat its normalized
    // dispersion is set to 1.
    if (std_bin.isNaN) {
      bin.map(i => (i, if (dispersions(i).isNaN) Double.NaN else 1.0))
    } else {
      bin.map(i => (i, (dispersions(i) - disp_mean_bin) / std_bin))
    }
  }

  def rank_genes(normalized_dispersions: Array[Double], top_k: Int): List[Int] = {
    if (top_k <= 0) {
      // no n_top_genes: all genes, ranked by descending normalized dispersion
      // (NaN last)
      normalized_dispersions.zipWithIndex.sortBy(-_._1).map(_._2).toList
    } else {
      // scanpy n_top_genes selection: the cutoff is the top_k-th largest
      // finite normalized dispersion; every gene whose nan_to_num value is
      // >= cutoff is selected (ties can select more than top_k genes).
      val finite = normalized_dispersions.filterNot(_.isNaN)
      val k = math.min(top_k, finite.length)
      if (k == 0) {
        List.empty
      } else {
        val cutoff = finite.sorted(Ordering[Double].reverse)(k - 1)
        normalized_dispersions.zipWithIndex.collect {
          case (v, i) if (if (v.isNaN) 0.0 else v) >= cutoff => i
        }.toList
      }
    }
  }

}
