package numerov;

import org.jfree.chart.ChartFactory;
import org.jfree.chart.JFreeChart;
import org.jfree.chart.axis.NumberAxis;
import org.jfree.chart.plot.PlotOrientation;
import org.jfree.chart.plot.XYPlot;
import org.jfree.chart.renderer.xy.XYBarRenderer;
import org.jfree.chart.renderer.xy.XYLineAndShapeRenderer;
import org.jfree.data.xy.XYSeries;
import org.jfree.data.xy.XYSeriesCollection;

import javax.imageio.ImageIO;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;

/**
 * Numerov Method — Schrodinger Equation for the Quantum Harmonic Oscillator.
 * Java implementation using JFreeChart for plots.
 */
public class Numerov {

    // ── Grid parameters ───────────────────────────────────────────────────────
    static final double X_MIN      = -8.0;
    static final double X_MAX      =  8.0;
    static final int    N_POINTS   = 10_000;
    static final double TOLERANCE  = 5e-9;
    static final double INIT_STEP  = 0.1;
    static final int    N_MAX      = 10;

    static final double[] xGrid;
    static final double   dx;

    static {
        xGrid = new double[N_POINTS];
        dx    = (X_MAX - X_MIN) / (N_POINTS - 1);
        for (int i = 0; i < N_POINTS; i++)
            xGrid[i] = X_MIN + i * dx;
    }

    // ── Logger ────────────────────────────────────────────────────────────────
    static void log(String section, String msg) {
        System.out.printf("[%-12s] %s%n", section, msg);
    }

    static void logSeparator() {
        System.out.println("=".repeat(65));
    }

    // ── ODE right-hand side ───────────────────────────────────────────────────
    /**
     * Returns the coefficient array used in the Numerov recurrence.
     * Computed for all grid points at once to avoid repeated per-step calls.
     */
    static double[] computeRhs(double energy) {
        double[] f = new double[N_POINTS];
        for (int i = 0; i < N_POINTS; i++)
            f[i] = 2.0 * (energy - 0.5 * xGrid[i] * xGrid[i]);
        return f;
    }

    // ── Numerov integration ───────────────────────────────────────────────────
    /**
     * Integrate the Schrodinger equation using the Numerov recurrence relation.
     *
     * The wavefunction is computed step by step from left to right across
     * the grid. Each point depends only on the two previous values, making
     * the method fully sequential.
     *
     * Boundary conditions: wavefunction starts at zero and is seeded with
     * a small value at the second point to initiate the integration.
     */
    static double[] numerov(double energy) {
        double[] psi = new double[N_POINTS];
        double[] f   = computeRhs(energy);
        psi[1]       = 1e-5;
        double dx2   = dx * dx;

        for (int i = 1; i < N_POINTS - 1; i++) {
            double num = 2.0 * (1.0 - 5 * dx2 / 12 * f[i]) * psi[i]
                       -       (1.0 +     dx2 / 12 * f[i - 1]) * psi[i - 1];
            psi[i + 1] = num / (1.0 + dx2 / 12 * f[i + 1]);
        }
        return psi;
    }

    // ── Eigenvalue search ─────────────────────────────────────────────────────
    /**
     * Search for the n-th eigenvalue by detecting sign changes of the
     * wavefunction at the right boundary as a function of the trial energy.
     *
     * Starting from energy = n + 0.01, the step is halved each time a sign
     * change is detected, until the step falls below TOLERANCE.
     *
     * The previous sign is cached to avoid a redundant Numerov call after
     * each step-back, reducing total calls by roughly one third.
     */
    static double findEnergy(int quantumNumber) {
        log("ENERGY", String.format(
            "Searching eigenvalue for n=%d  (start energy=%.4f)",
            quantumNumber, quantumNumber + 0.01));

        double energy    = quantumNumber + 0.01;
        double step      = INIT_STEP;
        double prevSign  = Math.signum(numerov(energy)[N_POINTS - 1]);
        int    iterations = 0;

        while (step > TOLERANCE) {
            energy += step;
            double currSign = Math.signum(numerov(energy)[N_POINTS - 1]);

            if (currSign != prevSign) {
                // Step back and halve — reuse prevSign, no extra Numerov call needed
                energy  -= step;
                step    *= 0.5;
                // prevSign remains valid for the position we stepped back to
            } else {
                prevSign = currSign;
            }
            iterations++;
        }

        double exact     = quantumNumber + 0.5;
        double errorPct  = Math.abs(energy - exact) / exact * 100.0;
        log("ENERGY", String.format(
            "  n=%2d -> energy=%.9f  |  exact=%.3f  |  err=%.3e%%  |  iter=%d",
            quantumNumber, energy, exact, errorPct, iterations));

        return energy;
    }

    // ── Wavefunction normalization with boundary truncation ───────────────────
    /**
     * Truncate boundary divergences and normalize the wavefunction.
     *
     * The Numerov solution grows exponentially near the grid edges due to
     * floating-point contamination from the unphysical growing solution.
     * Both boundaries are scanned inward until the growth stops, and those
     * regions are zeroed before normalization by the trapezoidal rule.
     */
    static double[] normalize(double[] psi, boolean verbose, int n) {
        double[] out = psi.clone();

        // Right boundary truncation
        int rightCut = N_POINTS - 1;
        for (int i = N_POINTS - 1; i > N_POINTS / 2; i--) {
            if (Math.abs(out[i]) > Math.abs(out[i - 1])) rightCut = i;
            else break;
        }
        for (int i = rightCut; i < N_POINTS; i++) out[i] = 0.0;

        // Left boundary truncation
        int leftCut = 0;
        for (int i = 0; i < N_POINTS / 2; i++) {
            if (Math.abs(out[i]) > Math.abs(out[i + 1])) leftCut = i;
            else break;
        }
        for (int i = 0; i <= leftCut; i++) out[i] = 0.0;

        if (verbose) {
            log("NORMALIZE", String.format(
                "  n=%2d -> left_cut=idx%d (x=%.3f)  right_cut=idx%d (x=%.3f)  zeroed=%d",
                n, leftCut, xGrid[leftCut], rightCut, xGrid[rightCut],
                leftCut + (N_POINTS - rightCut)));
        }

        double norm = trapz(out);
        if (norm <= 0) {
            log("NORMALIZE", String.format("  WARNING n=%2d: norm=0, skipping normalization", n));
            return out;
        }
        double sqrtNorm = Math.sqrt(norm);
        for (int i = 0; i < N_POINTS; i++) out[i] /= sqrtNorm;

        if (verbose) {
            log("NORMALIZE", String.format(
                "  n=%2d -> post-norm = %.9f  (expected ~1.0)", n, trapz(out)));
        }
        return out;
    }

    /**
     * Normalize the analytical wavefunction without boundary truncation,
     * since it decays naturally to zero.
     */
    static double[] normalizeAnalytical(double[] psi) {
        double norm = trapz(psi);
        if (norm <= 0) return psi.clone();
        double[] out     = psi.clone();
        double   sqrtNorm = Math.sqrt(norm);
        for (int i = 0; i < N_POINTS; i++) out[i] /= sqrtNorm;
        return out;
    }

    // ── Trapezoidal integration of psi^2 ─────────────────────────────────────
    static double trapz(double[] psi) {
        double sum = 0.0;
        for (int i = 0; i < N_POINTS - 1; i++)
            sum += 0.5 * (psi[i] * psi[i] + psi[i + 1] * psi[i + 1]) * dx;
        return sum;
    }

    // ── Hermite polynomials (recurrence relation) ─────────────────────────────
    static double hermite(int n, double x) {
        if (n == 0) return 1.0;
        if (n == 1) return 2.0 * x;
        double prev = 1.0, curr = 2.0 * x;
        for (int i = 2; i <= n; i++) {
            double next = 2.0 * x * curr - 2.0 * (i - 1) * prev;
            prev = curr;
            curr = next;
        }
        return curr;
    }

    /**
     * Compute the unnormalized analytical wavefunction for quantum number n.
     * The solution is a Gaussian envelope multiplied by the n-th Hermite polynomial.
     */
    static double[] analyticalPsi(int n) {
        double[] psi = new double[N_POINTS];
        for (int i = 0; i < N_POINTS; i++)
            psi[i] = Math.exp(-xGrid[i] * xGrid[i] / 2.0) * hermite(n, xGrid[i]);
        return psi;
    }

    // ── Classical forbidden region penetration probability ────────────────────
    /**
     * Compute the probability of finding the particle in the classically
     * forbidden region, where the total energy is less than the potential energy.
     *
     * Only trapezoid panels where both endpoints are outside the classical
     * turning point are summed, naturally handling the split integration
     * without explicitly separating left and right tails.
     */
    static double penetrationProbability(double[] psiNorm, double energy) {
        double limit = Math.sqrt(2.0 * energy);
        double prob  = 0.0;
        for (int i = 0; i < N_POINTS - 1; i++) {
            if (Math.abs(xGrid[i]) > limit && Math.abs(xGrid[i + 1]) > limit)
                prob += 0.5 * (psiNorm[i] * psiNorm[i] + psiNorm[i + 1] * psiNorm[i + 1]) * dx;
        }
        return prob;
    }

    // ── Sign matching between numerical and analytical wavefunctions ──────────
    static double[] matchSign(double[] psiNum, double[] psiAna) {
        double maxVal = 0;
        int    maxIdx = N_POINTS / 2;
        for (int i = N_POINTS / 4; i < 3 * N_POINTS / 4; i++)
            if (Math.abs(psiNum[i]) > maxVal) { maxVal = Math.abs(psiNum[i]); maxIdx = i; }

        if (Math.signum(psiNum[maxIdx]) != Math.signum(psiAna[maxIdx])) {
            double[] flipped = new double[N_POINTS];
            for (int i = 0; i < N_POINTS; i++) flipped[i] = -psiAna[i];
            return flipped;
        }
        return psiAna;
    }

    // ── Plot footer ───────────────────────────────────────────────────────────
    static void addFooter(Graphics2D g2, int width, int height) {
        String timestamp = LocalDateTime.now()
            .format(DateTimeFormatter.ofPattern("dd/MM/yyyy HH:mm:ss"));
        String text = "Generated with Java  |  Numerov-Schrodinger  |  " + timestamp;
        g2.setFont(new Font("SansSerif", Font.ITALIC, 11));
        g2.setColor(new Color(120, 120, 120));
        FontMetrics fm = g2.getFontMetrics();
        g2.drawString(text, width - fm.stringWidth(text) - 10, height - 6);
    }

    // ── Plot 1: Wavefunctions (2x3 grid) ──────────────────────────────────────
    static void plotWavefunctions(double[][] psis, double[] energies) throws IOException {
        log("PLOTS", "Generating wavefunctions.png ...");
        int cols = 3, rows = 2, W = 500, H = 360, FOOTER = 22;
        BufferedImage canvas = new BufferedImage(cols * W, rows * H + FOOTER, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2 = canvas.createGraphics();
        g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g2.setColor(Color.WHITE);
        g2.fillRect(0, 0, cols * W, rows * H + FOOTER);

        for (int n = 0; n <= 5; n++) {
            double[] psiAna = matchSign(psis[n], normalizeAnalytical(analyticalPsi(n)));

            XYSeries serNum = new XYSeries("Numerov");
            XYSeries serAna = new XYSeries("Analytical");
            for (int i = 0; i < N_POINTS; i += 10) {
                serNum.add(xGrid[i], psis[n][i]);
                serAna.add(xGrid[i], psiAna[i]);
            }

            XYSeriesCollection ds = new XYSeriesCollection();
            ds.addSeries(serNum);
            ds.addSeries(serAna);

            JFreeChart chart = ChartFactory.createXYLineChart(
                "n = " + n + "  |  energy = " + String.format("%.4f", energies[n]),
                "x (dimensionless)", "psi(x)",
                ds, PlotOrientation.VERTICAL, true, false, false);

            XYPlot plot = chart.getXYPlot();
            plot.setBackgroundPaint(Color.WHITE);
            plot.setDomainGridlinePaint(new Color(210, 210, 210));
            plot.setRangeGridlinePaint(new Color(210, 210, 210));

            XYLineAndShapeRenderer renderer = new XYLineAndShapeRenderer(true, false);
            renderer.setSeriesPaint(0, Color.RED);
            renderer.setSeriesStroke(0, new BasicStroke(2.0f));
            renderer.setSeriesPaint(1, Color.BLUE);
            renderer.setSeriesStroke(1, new BasicStroke(1.2f,
                BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER,
                10f, new float[]{6f, 3f}, 0f));
            plot.setRenderer(renderer);
            plot.getDomainAxis().setRange(X_MIN, X_MAX);

            // Classically forbidden region shading
            double turnPoint = Math.sqrt(2.0 * energies[n]);
            org.jfree.chart.plot.IntervalMarker leftRegion =
                new org.jfree.chart.plot.IntervalMarker(X_MIN, -turnPoint);
            leftRegion.setPaint(new Color(180, 150, 210, 50));
            leftRegion.setOutlinePaint(new Color(150, 100, 200, 80));
            leftRegion.setOutlineStroke(new BasicStroke(0.8f));
            leftRegion.setLabel("Forbidden region");
            leftRegion.setLabelFont(new Font("SansSerif", Font.ITALIC, 8));
            leftRegion.setLabelPaint(new Color(120, 80, 160));
            plot.addDomainMarker(leftRegion, org.jfree.chart.ui.Layer.BACKGROUND);

            org.jfree.chart.plot.IntervalMarker rightRegion =
                new org.jfree.chart.plot.IntervalMarker(turnPoint, X_MAX);
            rightRegion.setPaint(new Color(180, 150, 210, 50));
            rightRegion.setOutlinePaint(new Color(150, 100, 200, 80));
            rightRegion.setOutlineStroke(new BasicStroke(0.8f));
            plot.addDomainMarker(rightRegion, org.jfree.chart.ui.Layer.BACKGROUND);

            g2.drawImage(chart.createBufferedImage(W, H), (n % cols) * W, (n / cols) * H, null);
        }

        addFooter(g2, cols * W, rows * H + FOOTER);
        g2.dispose();
        ImageIO.write(canvas, "PNG", new File("wavefunctions.png"));
        log("PLOTS", "  wavefunctions.png saved");
    }

    // ── Plot 2: Classical penetration probability ──────────────────────────────
    static void plotPenetration(double[] penNum, double[] penAna) throws IOException {
        log("PLOTS", "Generating penetration.png ...");

        for (int n = 0; n <= N_MAX; n++)
            log("PLOTS", String.format(
                "  n=%2d -> numerical=%.6f  analytical=%.6f  diff=%.6f",
                n, penNum[n], penAna[n], Math.abs(penNum[n] - penAna[n])));

        XYSeries serNum = new XYSeries("Numerov");
        XYSeries serAna = new XYSeries("Analytical");
        for (int n = 0; n <= N_MAX; n++) {
            serNum.add(n - 0.15, penNum[n]);
            serAna.add(n + 0.15, penAna[n]);
        }
        XYSeriesCollection dataset = new XYSeriesCollection();
        dataset.addSeries(serNum);
        dataset.addSeries(serAna);

        JFreeChart chart = ChartFactory.createScatterPlot(
            "Classical Forbidden Region Penetration Probability",
            "Quantum number n", "Probability",
            dataset, PlotOrientation.VERTICAL, true, false, false);

        XYPlot plot = chart.getXYPlot();
        plot.setBackgroundPaint(Color.WHITE);
        plot.setDomainGridlinePaint(new Color(210, 210, 210));
        plot.setRangeGridlinePaint(new Color(210, 210, 210));
        ((NumberAxis) plot.getRangeAxis()).setAutoRangeIncludesZero(true);

        XYLineAndShapeRenderer renderer = new XYLineAndShapeRenderer(false, true);
        renderer.setSeriesPaint(0, Color.RED);
        renderer.setSeriesPaint(1, new Color(0, 80, 200));
        renderer.setSeriesShape(0, new java.awt.geom.Ellipse2D.Double(-5, -5, 10, 10));
        renderer.setSeriesShape(1, new java.awt.geom.GeneralPath(
            new java.awt.geom.Path2D.Double() {{
                moveTo(0, -5); lineTo(5, 5); lineTo(-5, 5); closePath();
            }}));
        plot.setRenderer(renderer);

        int W = 800, H = 500, FOOTER = 22;
        BufferedImage img = new BufferedImage(W, H + FOOTER, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2 = img.createGraphics();
        g2.setColor(Color.WHITE);
        g2.fillRect(0, 0, W, H + FOOTER);
        g2.drawImage(chart.createBufferedImage(W, H), 0, 0, null);
        addFooter(g2, W, H + FOOTER);
        g2.dispose();
        ImageIO.write(img, "PNG", new File("penetration.png"));
        log("PLOTS", "  penetration.png saved");
    }

    // ── Plot 3: Energy error (log scale) ──────────────────────────────────────
    static void plotEnergyError(double[] energies) throws IOException {
        log("PLOTS", "Generating energy_error.png ...");

        double[] errorsRaw  = new double[N_MAX + 1];
        double[] errorsPlot = new double[N_MAX + 1];
        XYSeries series     = new XYSeries("Error %");

        for (int n = 0; n <= N_MAX; n++) {
            double exact      = n + 0.5;
            double err        = Math.abs(energies[n] - exact) / exact * 100.0;
            errorsRaw[n]      = err;
            errorsPlot[n]     = Math.max(err, 1e-15);
            series.add((double) n, errorsPlot[n]);
            log("PLOTS", String.format(
                "  n=%2d -> energy=%.9f  exact=%.1f  err=%.4e%%",
                n, energies[n], exact, err));
        }

        XYSeriesCollection dataset = new XYSeriesCollection();
        dataset.addSeries(series);

        JFreeChart chart = ChartFactory.createXYBarChart(
            "Energy Percentage Error vs Analytical Solution",
            "Quantum number n", false,
            "Percentage error (%) - log scale", dataset,
            PlotOrientation.VERTICAL, false, false, false);

        XYPlot plot = chart.getXYPlot();
        plot.setBackgroundPaint(Color.WHITE);
        plot.setDomainGridlinePaint(new Color(210, 210, 210));
        plot.setRangeGridlinePaint(new Color(210, 210, 210));

        XYBarRenderer barRenderer = (XYBarRenderer) plot.getRenderer();
        barRenderer.setSeriesPaint(0, new Color(70, 130, 180));
        barRenderer.setMargin(0.2);
        barRenderer.setShadowVisible(false);

        NumberAxis domainAxis = (NumberAxis) plot.getDomainAxis();
        domainAxis.setRange(-0.5, N_MAX + 0.5);
        domainAxis.setTickUnit(new org.jfree.chart.axis.NumberTickUnit(1.0));

        org.jfree.chart.axis.LogarithmicAxis logAxis =
            new org.jfree.chart.axis.LogarithmicAxis("Percentage error (%) - log scale");
        logAxis.setAllowNegativesFlag(false);
        logAxis.setStrictValuesFlag(false);
        logAxis.setMinorTickCount(9);
        logAxis.setTickLabelPaint(Color.DARK_GRAY);
        plot.setRangeAxis(logAxis);

        int W = 900, H = 500, FOOTER = 22;
        BufferedImage img = new BufferedImage(W, H + FOOTER, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2 = img.createGraphics();
        g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g2.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        g2.setColor(Color.WHITE);
        g2.fillRect(0, 0, W, H + FOOTER);

        org.jfree.chart.ChartRenderingInfo info = new org.jfree.chart.ChartRenderingInfo();
        BufferedImage chartImg = new BufferedImage(W, H, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2chart = chartImg.createGraphics();
        chart.draw(g2chart, new java.awt.Rectangle(W, H), info);
        g2chart.dispose();
        g2.drawImage(chartImg, 0, 0, null);

        java.awt.geom.Rectangle2D plotArea = info.getPlotInfo().getDataArea();
        g2.setFont(new Font("SansSerif", Font.PLAIN, 9));
        g2.setColor(new Color(20, 50, 120));

        for (int n = 0; n <= N_MAX; n++) {
            double xRatio = (n - domainAxis.getRange().getLowerBound()) /
                            (domainAxis.getRange().getUpperBound() - domainAxis.getRange().getLowerBound());
            int xPx = (int)(plotArea.getX() + xRatio * plotArea.getWidth());

            double logMin = Math.log10(logAxis.getRange().getLowerBound());
            double logMax = Math.log10(logAxis.getRange().getUpperBound());
            double yRatio = (Math.log10(errorsPlot[n] * 1.8) - logMin) / (logMax - logMin);
            int    yPx    = (int)(plotArea.getMaxY() - yRatio * plotArea.getHeight());

            String label = errorsRaw[n] < 1e-13 ? "\u2248 0" :
                           String.format("%.1e", errorsRaw[n]);
            FontMetrics fm = g2.getFontMetrics();
            g2.drawString(label, xPx - fm.stringWidth(label) / 2, yPx);
        }

        addFooter(g2, W, H + FOOTER);
        g2.dispose();
        ImageIO.write(img, "PNG", new File("energy_error.png"));
        log("PLOTS", "  energy_error.png saved");
    }

    // ── Main ──────────────────────────────────────────────────────────────────
    public static void main(String[] args) throws IOException {
        String timestamp = LocalDateTime.now()
            .format(DateTimeFormatter.ofPattern("dd/MM/yyyy HH:mm:ss"));

        logSeparator();
        log("INIT",   "Numerov Method - Quantum Harmonic Oscillator (Java)");
        log("INIT",   "Started: " + timestamp);
        logSeparator();
        log("CONFIG", "X_MIN     = " + X_MIN);
        log("CONFIG", "X_MAX     = " + X_MAX);
        log("CONFIG", "N_POINTS  = " + N_POINTS);
        log("CONFIG", "dx        = " + String.format("%.6f", dx));
        log("CONFIG", "TOLERANCE = " + TOLERANCE);
        log("CONFIG", "N_MAX     = " + N_MAX);
        logSeparator();

        double[]   energies = new double[N_MAX + 1];
        double[][] psis     = new double[N_MAX + 1][];
        double[]   penNum   = new double[N_MAX + 1];
        double[]   penAna   = new double[N_MAX + 1];

        long t0 = System.currentTimeMillis();

        for (int n = 0; n <= N_MAX; n++) {
            log("STATE", ">>> Processing n=" + n + " <<<");

            double   energy   = findEnergy(n);
            double[] psiNorm  = normalize(numerov(energy), true, n);
            double[] psiAnaN  = normalizeAnalytical(analyticalPsi(n));
            double   exact    = n + 0.5;

            energies[n] = energy;
            psis[n]     = psiNorm;
            penNum[n]   = penetrationProbability(psiNorm, energy);
            penAna[n]   = penetrationProbability(psiAnaN, exact);

            log("RESULT", String.format(
                "n=%2d | energy=%.9f | exact=%.3f | err=%.4e%% | pen_num=%.5f | pen_ana=%.5f",
                n, energy, exact,
                Math.abs(energy - exact) / exact * 100.0,
                penNum[n], penAna[n]));
            logSeparator();
        }

        log("TIMING", String.format("Total computation time: %.3f s",
            (System.currentTimeMillis() - t0) / 1000.0));
        logSeparator();

        log("PLOTS", "Generating plots...");
        long tp0 = System.currentTimeMillis();
        plotWavefunctions(psis, energies);
        plotPenetration(penNum, penAna);
        plotEnergyError(energies);
        log("PLOTS", String.format("Plots generated in %.3f s",
            (System.currentTimeMillis() - tp0) / 1000.0));
        logSeparator();
        log("DONE", "All plots saved to the current directory.");
        logSeparator();
    }
}