/*
 * Copyright (c) 2017-2026 ETH Zürich
 *
 * This file is part of bdmm-prime.
 *
 * bdmm-prime is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or (at
 * your option) any later version.
 *
 * bdmm-prime is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with bdmm-prime. If not, see <https://www.gnu.org/licenses/>.
 */

package bdmmprime.distribution.flow;

import bdmmprime.distribution.BirthDeathMigrationDistribution;
import bdmmprime.distribution.Engine;
import bdmmprime.distribution.flow.flowSystems.InitialMatrixStrategy;
import bdmmprime.distribution.flow.intervals.Interval;
import bdmmprime.distribution.flow.intervals.IntervalUtils;
import bdmmprime.parameterization.CanonicalParameterization;
import bdmmprime.parameterization.Parameterization;
import bdmmprime.parameterization.SkylineMatrixParameter;
import bdmmprime.parameterization.SkylineVectorParameter;
import bdmmprime.parameterization.TimedParameter;
import bdmmprime.parameterization.TypeSet;
import beast.base.evolution.tree.TreeParser;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.Real;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.spec.inference.parameter.RealVectorParam;
import beast.base.spec.inference.parameter.SimplexParam;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Stream;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Tests that rate changes and rho sampling events scheduled before the start or after the end of the process do not
 * affect the likelihood. Such events occur when the process length is estimated while the change times or ages are
 * fixed.
 */
@ExtendWith(NoFlowFallbackExtension.class)
public class ChangeTimesOutsideProcessTest {

    private static final double PROCESS_LENGTH = 6.0;
    private static final double CHANGE_TIME = 4.0;

    private static final double TOLERANCE = 1e-5;

    // t3 is sampled at the end of the process
    private static final String NEWICK = "((t1[&type=0]:1.0,t2[&type=1]:0.5):1.5,(t3[&type=0]:2.0,t4[&type=1]:1.2):0.8);";

    /**
     * The rho sampling events of a test case, given by their times and their probabilities for each type.
     */
    private record RhoSampling(double[] times, double[] probabilities) { }

    private static final RhoSampling NO_RHO = new RhoSampling(new double[] {}, new double[] {});
    private static final RhoSampling RHO_AT_END = new RhoSampling(new double[] {PROCESS_LENGTH}, new double[] {0.3, 0.1});
    private static final RhoSampling RHO_INSIDE_AND_AT_END = new RhoSampling(
            new double[] {4.5, PROCESS_LENGTH}, new double[] {0.2, 0.6, 0.3, 0.1}
    );

    /**
     * The change times before the start and after the end of the process.
     */
    private record OutsideTimes(double[] earlyTimes, double[] lateTimes) { }

    private static final OutsideTimes NO_OUTSIDE_TIMES = new OutsideTimes(new double[] {}, new double[] {});
    private static final OutsideTimes[] OUTSIDE_TIMES = {
            NO_OUTSIDE_TIMES,
            new OutsideTimes(new double[] {}, new double[] {6.1}),
            new OutsideTimes(new double[] {}, new double[] {8.0}),
            new OutsideTimes(new double[] {}, new double[] {6.1, 8.0, 12.0}),
            new OutsideTimes(new double[] {-0.1}, new double[] {}),
            new OutsideTimes(new double[] {-3.0, -2.0, -0.1}, new double[] {}),
            new OutsideTimes(new double[] {-3.0, -0.1}, new double[] {6.1, 8.0})
    };

    /**
     * Creates the test cases. Format is { engine, initial matrix strategy, use inverse flow, max conditioning number,
     * rho sampling, change times outside the process }.
     */
    public static List<Arguments> getTestCases() {
        List<Arguments> testCases = new ArrayList<>();

        for (RhoSampling rhoSampling : new RhoSampling[] {NO_RHO, RHO_AT_END, RHO_INSIDE_AND_AT_END}) {
            for (OutsideTimes outsideTimes : OUTSIDE_TIMES) {
                testCases.add(Arguments.of(
                        Engine.classic, InitialMatrixStrategy.identity, false, 1e8, rhoSampling, outsideTimes
                ));

                for (InitialMatrixStrategy strategy : InitialMatrixStrategy.values()) {
                    for (boolean useInverseFlow : new boolean[] {false, true}) {
                        for (double maxConditioningNumber : new double[] {1e8, 5.0}) {
                            testCases.add(Arguments.of(
                                    Engine.flow, strategy, useInverseFlow, maxConditioningNumber, rhoSampling, outsideTimes
                            ));
                        }
                    }
                }
            }
        }

        return testCases;
    }

    @ParameterizedTest
    @MethodSource("getTestCases")
    public void testOutsideRateChangesAreIgnored(Engine engine, InitialMatrixStrategy strategy, boolean useInverseFlow,
                                                 double maxConditioningNumber, RhoSampling rhoSampling, OutsideTimes outsideTimes) {
        double expected = this.computeLogLikelihood(
                Engine.classic, strategy, useInverseFlow, maxConditioningNumber, rhoSampling, NO_OUTSIDE_TIMES
        );
        double actual = this.computeLogLikelihood(
                engine, strategy, useInverseFlow, maxConditioningNumber, rhoSampling, outsideTimes
        );

        assertEquals(expected, actual, TOLERANCE);
    }

    @ParameterizedTest
    @MethodSource("getTestCases")
    public void testOutsideRhoSamplingIsIgnored(Engine engine, InitialMatrixStrategy strategy, boolean useInverseFlow,
                                                double maxConditioningNumber, RhoSampling rhoSampling, OutsideTimes outsideTimes) {
        double expected = this.computeLogLikelihood(
                Engine.classic, strategy, useInverseFlow, maxConditioningNumber, rhoSampling, NO_OUTSIDE_TIMES
        );
        double actual = this.computeLogLikelihood(
                engine, strategy, useInverseFlow, maxConditioningNumber,
                this.addOutsideRhoSampling(rhoSampling, outsideTimes), outsideTimes
        );

        assertEquals(expected, actual, TOLERANCE);
    }

    /**
     * Adds a rho sampling event at each of the given times.
     */
    private RhoSampling addOutsideRhoSampling(RhoSampling rhoSampling, OutsideTimes outsideTimes) {
        return new RhoSampling(
                this.addOutsideValues(outsideTimes.earlyTimes(), rhoSampling.times(), outsideTimes.lateTimes()),
                this.addOutsideValues(
                        this.createConstantArray(2 * outsideTimes.earlyTimes().length, 0.7),
                        rhoSampling.probabilities(),
                        this.createConstantArray(2 * outsideTimes.lateTimes().length, 0.7)
                )
        );
    }

    @Test
    public void testIntervalsEndAtProcessLength() {
        Parameterization parameterization = this.createParameterization(
                NO_RHO, new OutsideTimes(new double[] {}, new double[] {6.1, 8.0})
        );
        List<Interval> intervals = IntervalUtils.getIntervals(parameterization);

        assertEquals(
                List.of(new Interval(0, 0, 0.0, CHANGE_TIME), new Interval(1, 1, CHANGE_TIME, PROCESS_LENGTH)),
                intervals
        );
    }

    /**
     * Computes the log-likelihood of the test tree under the two-type model with the given change times.
     */
    private double computeLogLikelihood(Engine engine, InitialMatrixStrategy strategy, boolean useInverseFlow,
                                        double maxConditioningNumber, RhoSampling rhoSampling, OutsideTimes outsideTimes) {
        BirthDeathMigrationDistribution density = new BirthDeathMigrationDistribution();
        density.initByName(
                "engine", engine,
                "parameterization", this.createParameterization(rhoSampling, outsideTimes),
                "startTypePriorProbs", new SimplexParam(new double[] {0.4, 0.6}),
                "conditionOnSurvival", true,
                "tree", new TreeParser(NEWICK, false, false, true, 0),
                "typeLabel", "type",
                "initialMatrixStrategy", strategy,
                "useInverseFlow", useInverseFlow,
                "maxConditioningNumber", maxConditioningNumber,
                "parallelize", false
        );

        return density.calculateLogP();
    }

    /**
     * Creates the two-type parameterization. Birth and sampling rates change at the change time and at each of the
     * given times outside the process.
     */
    private Parameterization createParameterization(RhoSampling rhoSampling, OutsideTimes outsideTimes) {
        double[] changeTimes = this.addOutsideValues(
                outsideTimes.earlyTimes(), new double[] {CHANGE_TIME}, outsideTimes.lateTimes()
        );

        int numEarlyValues = 2 * outsideTimes.earlyTimes().length;
        int numLateValues = 2 * outsideTimes.lateTimes().length;

        double[] birthRates = this.addOutsideValues(
                this.createConstantArray(numEarlyValues, 5.0),
                new double[] {2.0, 1.8, 1.5, 1.4},
                this.createConstantArray(numLateValues, 3.0)
        );
        double[] samplingRates = this.addOutsideValues(
                this.createConstantArray(numEarlyValues, 1.0),
                new double[] {0.3, 0.4, 0.5, 0.6},
                this.createConstantArray(numLateValues, 2.0)
        );

        Parameterization parameterization = new CanonicalParameterization();
        parameterization.initByName(
                "typeSet", new TypeSet(2),
                "processLength", new RealScalarParam<>(PROCESS_LENGTH, NonNegativeReal.INSTANCE),
                "birthRate", this.createSkylineVector(changeTimes, birthRates),
                "deathRate", this.createSkylineVector(null, new double[] {0.8}),
                "samplingRate", this.createSkylineVector(changeTimes, samplingRates),
                "removalProb", this.createSkylineVector(null, new double[] {0.7}),
                "birthRateAmongDemes", this.createSkylineMatrix(0.1),
                "migrationRate", this.createSkylineMatrix(0.3),
                "rhoSampling", this.createRhoSamplingParameter(rhoSampling)
        );

        return parameterization;
    }

    private SkylineVectorParameter createSkylineVector(double[] changeTimes, double[] values) {
        return new SkylineVectorParameter(
                changeTimes == null ? null : new RealVectorParam<>(changeTimes, Real.INSTANCE),
                new RealVectorParam<>(values, NonNegativeReal.INSTANCE), 2);
    }

    private SkylineMatrixParameter createSkylineMatrix(double value) {
        return new SkylineMatrixParameter(
                null, new RealVectorParam<>(new double[] {value}, NonNegativeReal.INSTANCE), 2);
    }

    private TimedParameter createRhoSamplingParameter(RhoSampling rhoSampling) {
        if (rhoSampling.times().length == 0) {
            return null;
        }

        return new TimedParameter(
                new RealVectorParam<>(rhoSampling.times(), Real.INSTANCE),
                new RealVectorParam<>(rhoSampling.probabilities(), NonNegativeReal.INSTANCE), 2);
    }

    private double[] createConstantArray(int length, double value) {
        double[] array = new double[length];
        Arrays.fill(array, value);
        return array;
    }

    private double[] addOutsideValues(double[] earlyValues, double[] values, double[] lateValues) {
        return Stream.of(earlyValues, values, lateValues).flatMapToDouble(Arrays::stream).toArray();
    }

}
