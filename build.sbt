name := "ScRNA Pipeline"
version := "1.0"
// Match the target server exactly: Spark 3.5.9 is a Scala 2.12 build.
scalaVersion := "2.12.18"

Compile / run / javaOptions ++= Seq("-Xmx20G")//, "-XX:StartFlightRecording,filename=recording_20g_newpca.jfr")

// Spark is supplied by spark-submit at runtime, so it is "provided":
// excluded from the assembly jar, but still needed for `sbt run` (see below).
libraryDependencies ++= Seq(
  "org.apache.spark" %% "spark-sql" % "3.5.9" % "provided",
  "org.apache.spark" %% "spark-mllib" % "3.5.9" % "provided",
  "org.scalatest" %% "scalatest" % "3.2.19" % Test
)

// Tests fork a JVM so Spark 3.5 can run on Java 17 (same --add-opens list as
// run_jar.sh). "provided" deps are on the Test classpath, so no Spark install
// is needed to run `sbt test`.
Test / fork := true
// Spark 3.5 does not run on Java 24+ (SecurityManager removal makes Hadoop's
// javax.security.auth.Subject.getSubject throw UnsupportedOperationException),
// so fork tests with Java 17 even when sbt itself runs on a newer JDK.
Test / javaHome := {
  val j17 = file("/usr/lib/jvm/java-17-openjdk")
  if (j17.exists()) Some(j17) else None
}
Test / javaOptions ++= Seq("-Xmx4g") ++ Seq(
  "--add-exports=java.base/sun.nio.ch=ALL-UNNAMED",
  "--add-opens=java.base/java.lang=ALL-UNNAMED",
  "--add-opens=java.base/java.lang.invoke=ALL-UNNAMED",
  "--add-opens=java.base/java.lang.reflect=ALL-UNNAMED",
  "--add-opens=java.base/java.io=ALL-UNNAMED",
  "--add-opens=java.base/java.net=ALL-UNNAMED",
  "--add-opens=java.base/java.nio=ALL-UNNAMED",
  "--add-opens=java.base/java.math=ALL-UNNAMED",
  "--add-opens=java.base/java.util=ALL-UNNAMED",
  "--add-opens=java.base/java.util.concurrent=ALL-UNNAMED",
  "--add-opens=java.base/java.util.concurrent.atomic=ALL-UNNAMED",
  "--add-opens=java.base/sun.nio.ch=ALL-UNNAMED",
  "--add-opens=java.base/sun.nio.cs=ALL-UNNAMED",
  "--add-opens=java.base/sun.security.action=ALL-UNNAMED",
  "--add-opens=java.base/sun.util.calendar=ALL-UNNAMED"
)
// libraryDependencies +="org.scala-lang.modules" %% "scala-parallel-collections" % "1.2.0"
// libraryDependencies ++= Seq(
//   "org.scalanlp" %% "breeze" % "2.1.0",
//   "org.scalanlp" %% "breeze-viz" % "2.1.0"
// )
// libraryDependencies += "org.scala-lang" %% "toolkit" % "0.7.0"
// libraryDependencies += "com.nrinaudo" %% "kantan.csv" % "0.8.0"

import sbtassembly.AssemblyPlugin
import sbtassembly.MergeStrategy

assembly / assemblyMergeStrategy := {
  case PathList("META-INF", xs @ _*) => MergeStrategy.discard
  case _                              => MergeStrategy.first
}

// `sbt run` uses the Runtime classpath, which drops "provided" deps; run on the
// Compile classpath instead so Spark is visible in local `sbt run` as well.
Compile / run := Defaults.runTask(Compile / fullClasspath, Compile / run / mainClass, Compile / run / runner).evaluated

// spark-submit supplies Spark, Hadoop and the Scala library at runtime;
// the fat jar only carries first-party code plus libs Spark does not provide
// (breeze, kantan, ...). "provided" deps are automatically excluded.
assembly / assemblyJarName := "scrna-pipeline.jar"
assembly / assemblyOption := (assembly / assemblyOption).value.withIncludeScala(false)
