package distributed

import org.apache.spark.mllib.linalg.distributed.RowMatrix
import org.apache.spark.sql.SparkSession
import org.scalatest.funsuite.AnyFunSuite

import scala.io.Source

/** Parity tests: each Spark pipeline stage must reproduce the scanpy reference
  * outputs checked in under src/test/resources/parity (see its README.md).
  *
  * Each test feeds a stage the same input scanpy consumed (exported as CSV),
  * so stages are compared in isolation.
  */
class ParitySpec extends AnyFunSuite {

  private lazy val spark: SparkSession = SparkSession.builder()
    .master("local[2]")
    .appName("parity-tests")
    .config("spark.ui.enabled", "false")
    .config("spark.driver.maxResultSize", "1g")
    .getOrCreate()
  private lazy val sc = spark.sparkContext
  sc.setLogLevel("WARN")

  override def suiteName: String = "scanpy parity"

  // sbt 2.x packages test resources into a tests jar, whose jar: URLs
  // sc.textFile cannot read; fall back to the source tree (the forked test
  // JVM runs with the project root as working directory).
  private def res(name: String): String = {
    val url = getClass.getResource("/parity/" + name)
    if (url.getProtocol == "file") url.getPath
    else java.nio.file.Paths.get("src/test/resources/parity", name).toAbsolutePath.toString
  }

  private def denseCsv(name: String) = Pipeline.read_dense_csv(res(name))(sc)

  private def matrix(name: String): Array[Array[Double]] =
    denseCsv(name).collect().map(_.toArray)

  private def bools(name: String): Array[Boolean] =
    Source.fromFile(res(name)).getLines().map(_.trim.toBoolean).toArray

  private def doubles(name: String): Array[Double] =
    Source.fromFile(res(name)).getLines().flatMap(_.split(",")).map(_.trim.toDouble).toArray

  private def shape(a: Array[Array[Double]]): String =
    s"${a.length} x ${if (a.isEmpty) 0 else a.head.length}"

  /** max |a-b| / max(1, |b|) over all elements */
  private def maxRelDiff(a: Array[Array[Double]], b: Array[Array[Double]]): Double = {
    var m = 0.0
    for (i <- a.indices; j <- a(i).indices) {
      val r = math.abs(a(i)(j) - b(i)(j)) / math.max(1.0, math.abs(b(i)(j)))
      if (r > m) m = r
    }
    m
  }

  test("filtering (cells min_genes=200, genes min_cells=3) matches scanpy") {
    val input = denseCsv("input.csv")
    // same order as scanpy_wf.runTest: cells first, then genes on the
    // cell-filtered matrix
    val kr = Pipeline.filter_cells_mask(input, 200)
    val filteredT = Pipeline.remove_rows_with_mask(input, kr)
    val kc = Pipeline.filter_genes_mask(filteredT, 3)
    val filtered = Pipeline.remove_columns_with_mask(filteredT, kc)

    val actual = filtered.collect().map(_.toArray)
    val expected = matrix("filtered.csv")
    assert(actual.length === expected.length,
      s"cell count: scala ${actual.length} vs scanpy ${expected.length}")
    assert(actual.head.length === expected.head.length,
      s"gene count: scala ${actual.head.length} vs scanpy ${expected.head.length}")
    // filtering only selects rows/columns of integer counts -> exact match
    var mismatches = 0L
    for (i <- actual.indices; j <- actual(i).indices)
      if (actual(i)(j) != expected(i)(j)) mismatches += 1
    assert(mismatches === 0L, s"$mismatches mismatching entries in filtered matrix")
  }

  test("normalize_total(1e4) + log1p matches scanpy") {
    val filtered = denseCsv("filtered.csv")
    val logm = Pipeline.log1p_matrix(Pipeline.normalize_total(filtered, 10000))
    val actual = logm.collect().map(_.toArray)
    val expected = matrix("lognorm.csv")
    assert(shape(actual) === shape(expected),
      s"shape: scala ${shape(actual)} vs scanpy ${shape(expected)}")
    val d = maxRelDiff(actual, expected)
    // scanpy computes in float32, Scala in float64
    assert(d < 1e-4, s"max relative diff $d exceeds 1e-4")
  }

  test("HVG selection (top 1000) matches scanpy seurat flavor") {
    val logm = denseCsv("lognorm.csv")
    val rows = logm.count()
    val ranks = HighlyVariableGenes.fit(logm, rows, 20, 1000)
    val actual = ranks.toSet
    val expected = bools("hvg_mask.csv").zipWithIndex.collect { case (true, i) => i }.toSet
    val overlap = actual.intersect(expected).size
    assert(actual === expected,
      s"HVG sets differ: overlap $overlap/${expected.size}; " +
        s"only-scanpy=${(expected -- actual).toList.sorted}; " +
        s"only-scala=${(actual -- expected).toList.sorted}")

    // the selected columns must reproduce scanpy's HVG-subset matrix
    val hvgMat = Pipeline.keep_highly_variable(logm, ranks, 1000)
    val actualM = hvgMat.rows.collect().map(_.toArray)
    val expectedM = matrix("lognorm_hvg.csv")
    assert(shape(actualM) === shape(expectedM),
      s"HVG matrix shape: scala ${shape(actualM)} vs scanpy ${shape(expectedM)}")
    val d = maxRelDiff(actualM, expectedM)
    assert(d < 1e-6, s"HVG-subset matrix max relative diff $d exceeds 1e-6")
  }

  test("PCA matches scanpy arpack on the scaled HVG matrix") {
    val scaled = denseCsv("scaled_hvg.csv")
    val rm = new RowMatrix(scaled)
    val k = 50
    // computeSVD does not center; PCA does. scanpy's scale() leaves tiny
    // float32 residual column means, so center explicitly like
    // computePrincipalComponents does.
    val mean = rm.computeColumnSummaryStatistics().mean
    val centered = new RowMatrix(rm.rows.map { v =>
      org.apache.spark.mllib.linalg.Vectors.dense(
        v.toArray.zip(mean.toArray).map { case (a, m) => a - m })
    })
    val svd = centered.computeSVD(k, computeU = false)   // V is d x k (genes x comps)
    val V = svd.V
    val expectedPCs = matrix("pca_PCs.csv")              // d x ncomps (genes x PCs)
    val evr = doubles("pca_evr.csv")
    val kk = math.min(k, expectedPCs.head.length)

    // components are defined up to sign: align, then compare. Only the top
    // components have eigenvalues separated enough to compare vector-wise.
    val topComponents = math.min(10, kk)
    val diffs = (0 until kk).map { j =>
      val dot = (0 until V.numRows).map(i => V(i, j) * expectedPCs(i)(j)).sum
      val sign = if (dot >= 0) 1.0 else -1.0
      (0 until V.numRows).map(i => math.abs(V(i, j) - sign * expectedPCs(i)(j))).max
    }
    info(diffs.zipWithIndex.map { case (d, j) => f"PC$j=$d%.2e" }.mkString(" "))
    (0 until topComponents).foreach { j =>
      assert(diffs(j) < 5e-3, s"PC $j: max abs diff after sign alignment ${diffs(j)} >= 5e-3")
    }

    // explained variance ratio is sign/subspace independent: compare all k.
    // The denominator is the TOTAL variance (all components), not just the
    // top k: sum of squared singular values over the full spectrum equals
    // the total sum of squares of the centered matrix.
    val s = svd.s.toArray
    val total = centered.rows.map(v => v.toArray.map(x => x * x).sum).sum()
    (0 until kk).foreach { j =>
      val scalaEvr = s(j) * s(j) / total
      val rel = math.abs(scalaEvr - evr(j)) / evr(j)
      assert(rel < 1e-2, s"EVR $j: scala $scalaEvr vs scanpy ${evr(j)} (rel $rel)")
    }
  }

  test("read_parquet reproduces the dense CSV fixture (converter layout)") {
    import spark.implicits._
    val dense = denseCsv("input.csv")
    val expected = matrix("input.csv")
    val nGenes = expected.head.length

    // write the same matrix in the scripts/hdf5converter parquet layout
    val dir = java.nio.file.Files.createTempDirectory("parquet_fixture").toString
    val cells = dense.zipWithIndex().map { case (v, i) =>
      val nz = v.toArray.zipWithIndex.filter(_._1 != 0.0)
      (s"CELL-$i", nz.map(_._2).toArray, nz.map(_._1).toArray)
    }.toDF("cell_id", "indices", "values")
    // single part-file so collect() order is preserved; across multiple
    // part-files Spark does not guarantee read order (cell_id is a column,
    // so order-sensitive consumers must key on it, not on row position)
    cells.coalesce(1).write.parquet(s"$dir/input_cells.parquet")
    val vars = (0 until nGenes).map(i => (i, s"ENSG$i", s"GENE-$i", false))
      .toDF("gene_id", "feature_id", "name", "mt")
    vars.write.parquet(s"$dir/input_var.parquet")

    val actual = Pipeline.read_parquet(dir)(spark).collect().map(_.toArray)
    assert(actual.length === expected.length,
      s"cell count: parquet ${actual.length} vs csv ${expected.length}")
    assert(actual.head.length === nGenes, s"gene count: parquet ${actual.head.length} vs csv $nGenes")
    // counts are integers stored as doubles -> exact match
    var mismatches = 0L
    for (i <- actual.indices; j <- actual(i).indices)
      if (actual(i)(j) != expected(i)(j)) mismatches += 1
    assert(mismatches === 0L, s"$mismatches mismatching entries in parquet-read matrix")
  }
}
