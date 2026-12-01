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
import bdmmprime.parameterization.CanonicalParameterization;
import bdmmprime.parameterization.Parameterization;
import bdmmprime.parameterization.SkylineMatrixParameter;
import bdmmprime.parameterization.SkylineVectorParameter;
import bdmmprime.parameterization.TypeSet;
import beast.base.evolution.tree.TreeParser;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.spec.inference.parameter.RealVectorParam;
import beast.base.spec.inference.parameter.SimplexParam;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Tests that NoFlowFallbackExtension detects when the flow engine falls back to the classic engine.
 */
public class NoFlowFallbackExtensionTest {

    @Test
    public void testFallbackIsDetected() {
        // intervals cannot be split for a max conditioning number below one, which forces a fallback
        assertEquals(1, this.countFallbacks(0.5));
    }

    @Test
    public void testSuccessfulEvaluationIsNotReported() {
        assertEquals(0, this.countFallbacks(1e8));
    }

    /**
     * Returns the number of fallbacks detected during a single likelihood evaluation.
     */
    private int countFallbacks(double maxConditioningNumber) {
        BirthDeathMigrationDistribution density = this.createDensity(maxConditioningNumber);
        NoFlowFallbackExtension extension = new NoFlowFallbackExtension();

        extension.startCapturing();
        density.calculateLogP();
        return extension.stopCapturing().size();
    }

    private BirthDeathMigrationDistribution createDensity(double maxConditioningNumber) {
        Parameterization parameterization = new CanonicalParameterization();
        parameterization.initByName(
                "typeSet", new TypeSet(2),
                "processLength", new RealScalarParam<>(6.0, NonNegativeReal.INSTANCE),
                "birthRate", this.createSkylineVector(2.0, 1.8),
                "deathRate", this.createSkylineVector(0.8, 0.7),
                "samplingRate", this.createSkylineVector(0.3, 0.4),
                "removalProb", this.createSkylineVector(0.7, 0.7),
                "birthRateAmongDemes", this.createSkylineMatrix(0.1),
                "migrationRate", this.createSkylineMatrix(0.3)
        );

        BirthDeathMigrationDistribution density = new BirthDeathMigrationDistribution();
        density.initByName(
                "engine", Engine.flow,
                "parameterization", parameterization,
                "startTypePriorProbs", new SimplexParam(new double[] {0.4, 0.6}),
                "tree", new TreeParser("(t1[&type=0]:1.0,t2[&type=1]:0.5):0.0;", false, false, true, 0),
                "typeLabel", "type",
                "maxConditioningNumber", maxConditioningNumber,
                "parallelize", false
        );

        return density;
    }

    private SkylineVectorParameter createSkylineVector(double... values) {
        return new SkylineVectorParameter(null, new RealVectorParam<>(values, NonNegativeReal.INSTANCE), 2);
    }

    private SkylineMatrixParameter createSkylineMatrix(double value) {
        return new SkylineMatrixParameter(
                null, new RealVectorParam<>(new double[] {value}, NonNegativeReal.INSTANCE), 2);
    }

}
