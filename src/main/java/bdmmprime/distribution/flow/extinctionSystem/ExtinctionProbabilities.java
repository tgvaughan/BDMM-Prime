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

package bdmmprime.distribution.flow.extinctionSystem;

import org.apache.commons.math3.ode.ContinuousOutputModel;

/**
 * This class is a lightweight wrapper of the integration output of ExtinctionProbabilitiesODESystem. The output
 * contains both the extinction probability p0 and the survival probability 1 - p0, each integrated directly.
 * This allows to conveniently query either probability at a given time, and each keeps its relative accuracy
 * even when it is close to 0.
 */
public class ExtinctionProbabilities {

    private final ContinuousOutputModel[] outputModels;
    private final int n;
    private boolean validateProbabilities = false;

    public ExtinctionProbabilities(ContinuousOutputModel[] outputModels, int n) {
        this.outputModels = outputModels;
        this.n = n;
    }

    /**
     * Returns the extinction probability for the given output model at the given time.
     * Note that this method is thread-safe.
     */
    public double[] getProbability(ContinuousOutputModel output, double time) {
        synchronized (output) {
            return this.extractBlock(output, time, 0);
        }
    }

    /**
     * Returns the survival probability (one minus the extinction probability) for the given output model at the
     * given time. Note that this method is thread-safe.
     */
    public double[] getSurvivalProbability(ContinuousOutputModel output, double time) {
        synchronized (output) {
            return this.extractBlock(output, time, this.n);
        }
    }

    /**
     * Returns the extinction probability for the given output model at the given time.
     * Note that this method is not thread-safe.
     */
    public double[] unsafeGetProbability(ContinuousOutputModel output, double time) {
        return this.extractBlock(output, time, 0);
    }

    /**
     * Returns the extinction probability at the given time.
     * Note that this method is thread-safe.
     * @param time the time.
     * @return the extinction probability at the given time.
     */
    public double[] getProbability(double time) {
        return this.getProbability(this.getOutputModel(time), time);
    }

    /**
     * Returns the survival probability (one minus the extinction probability) at the given time.
     * Note that this method is thread-safe.
     * @param time the time.
     * @return the survival probability at the given time.
     */
    public double[] getSurvivalProbability(double time) {
        return this.getSurvivalProbability(this.getOutputModel(time), time);
    }

    /**
     * Returns the continuous output model for the given time. If the time lies on a boundary, the model of the
     * interval that ends there is returned.
     * <p>
     * Only the initial times of the models are compared. They are exact, while the final times are subject to
     * rounding errors of the integration and can leave gaps between the models.
     */
    public ContinuousOutputModel getOutputModel(double time) {
        for (int i = this.outputModels.length - 1; i > 0; i--) {
            if (time <= this.outputModels[i].getInitialTime()) {
                return this.outputModels[i];
            }
        }

        return this.outputModels[0];
    }

    /**
     * Enables or disables that an error is thrown when getProbability does not return
     * a valid probability (outside [0, 1]).
     */
    public void validateProbabilities(boolean validateProbabilities) {
        this.validateProbabilities = validateProbabilities;
    }

    /**
     * Returns a new array with the n entries of the interpolated state that start at the given offset.
     * Note that this method is not thread-safe.
     */
    private double[] extractBlock(ContinuousOutputModel output, double time, int offset) {
        output.setInterpolatedTime(time);
        double[] interpolatedState = output.getInterpolatedState();

        double[] probabilities = new double[this.n];
        System.arraycopy(interpolatedState, offset, probabilities, 0, this.n);

        this.validateIfEnabled(probabilities);
        return probabilities;
    }

    /**
     * Throws an error if validation is enabled and the given probabilities are not valid probabilities.
     * Interpolation can give rise to values slightly outside [0, 1].
     */
    private void validateIfEnabled(double[] probabilities) {
        if (!this.validateProbabilities) return;

        for (int i = 0; i < this.n; i++) {
            if (probabilities[i] < -0.01 || 1.01 < probabilities[i]) {
                throw new IllegalStateException("Invalid probability found.");
            }
        }
    }

}
