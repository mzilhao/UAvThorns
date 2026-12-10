#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <cctk_Functions.h>
#include "TargetTracker.h"

/*
 * Functions related to updating the flags based on the current parameters,
 * since they can have been steered.
 * 
 * The wrapper function called in the schedule is UpdateFlagsFromParameters, 
 * which calls the helper functions for each target and is located at the end
 * of this file.
 */


////////////////////////////////////////////////////////////////////////////////
// Helper function to decide if the flags for a target possibly need to be 
// updated based on the current parameters.
////////////////////////////////////////////////////////////////////////////////

CCTK_INT FlagsUpdateCondition(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // WARNING: Although tracking and CoM can be independent, we update flags
    //          if either is due. It doesn't appear strictly necessary as of writing,
    //          but it keeps things consistent and grouped.
    //          The CoM still relies on the tracker location, which is only updated in
    //          `TargetTracker_SetSurfaces`, so this doesn't get rid of the one-pass lag.

    // NOTE: For now, as a design choice, we only update on tracking/CoM iterations
    //       and not at every iteration.

    // The "every" parameters are > 0 and only STEERABLE=RECOVER
    CCTK_INT res = ( 
        (
            (track[itarget] || is_tracked[itarget]) 
            && (cctk_iteration % track_every[itarget] == 0)
        )
     || (
            (compute_com[itarget] || is_com_computed[itarget]) 
            && (cctk_iteration % com_every[itarget] == 0)
        )
    );
    return res;
}

////////////////////////////////////////////////////////////////////////////////
// Helper function to update the is_tracked flag.
////////////////////////////////////////////////////////////////////////////////
void UpdateIsTracked(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // Value of the flag before possible update
    CCTK_INT was_tracked = is_tracked[itarget];

    // Update value of internal is_tracked flag 
    // based on track parameter (which is STEERABLE=ALWAYS)
    is_tracked[itarget] = track[itarget];

    // Info in case of change
    if (verbose) {
        if (is_tracked[itarget] != was_tracked) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d 'track' changed to %s.", 
                cctk_iteration, cctk_time, itarget,
                is_tracked[itarget] ? "'yes'" : "'no'");
        }
    }

    return;
}

////////////////////////////////////////////////////////////////////////////////
// Helper function to update is_loc_from_surface flag.
// We also check validity of the surface index.
////////////////////////////////////////////////////////////////////////////////

void UpdateIsLocFromSurface(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // Value of the flag before possible update
    CCTK_INT was_loc_from_surface = is_loc_from_surface[itarget];

    // Update value of internal is_loc_from_surface flag 
    // based on loc_from_surface_mode parameter (which is STEERABLE=ALWAYS)
    is_loc_from_surface[itarget] = loc_from_surface_mode[itarget];

    // Info in case of change
    if (verbose) {
        if (is_loc_from_surface[itarget] != was_loc_from_surface) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d changed to %s mode.", 
                cctk_iteration, cctk_time, itarget,
                is_loc_from_surface[itarget] ? "'surface to tracker'" : "'tracker to surface'");
        }
    }

    // Check validity of the surface index if in surface to tracker mode
    if (is_loc_from_surface[itarget]) {
        // Not sure the second can happen in here because the relevant parameters
        // are not always steerable, so they pass through ParamCheck.
        // The first one can happen when steering loc_to_surface_mode from no to yes.
        // NOTE: This will be issued and terminate even if the target is not tracked nor active
        if (which_surface_to_store_info[itarget] == -1 || which_surface_to_store_info[itarget] >= nsurfaces) {
            char error_message [1000];
            sprintf(error_message,  "For target %d, 'loc_from_surface_mode' is yes "
                                    "but 'which_surface_to_store_info = %d' is invalid.",
                                    itarget, which_surface_to_store_info[itarget]);
        
            TerminateHelper(CCTK_PASS_CTOC, error_message, itarget);

        }
    }
    
    return;
}

////////////////////////////////////////////////////////////////////////////////
// Helper function to update adjustment flags and interface.
// It takes care of the mutual exclusion between opposite and adjustment.
// It outputs info messages if verbose is on.
////////////////////////////////////////////////////////////////////////////////

void UpdateAdjustment(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // Values of the flags before possible update
    CCTK_INT was_opposite = is_opposite[itarget];
    CCTK_INT was_adjusted = is_adjusted[itarget];

    // We need to separate the cases, since opposite and adjustment are mutually exclusive.
    // We check the 'previous' flags against the current parameters (which are STEERABLE=ALWAYS)
    // WARNING: CCTK_ParameterSet will only take effect at the next DECLARE_CCTK_PARAMETERS,
    //          so we need to set the flags manually.
    
    // Case 0: both opposite and adjustment are "simultaneously" activated, which is not allowed.
    //         (Note that it is "simultaneous" modulo the update frequency.)
    if (   !was_opposite && track_opposite[itarget] 
        && !was_adjusted && tracker_adjust[itarget]) {
        char error_message [1000];
        sprintf(error_message,  "For target %d, 'track_opposite' and 'tracker_adjust' were both activated "
                                "since the last update, which is not allowed.", itarget);
        TerminateHelper(CCTK_PASS_CTOC, error_message, itarget);
        return;
    
    // Case 1: opposite to adjustment
    } else if (was_opposite && tracker_adjust[itarget]) {
        
        // Set track_opposite parameter, will be effective at the next DECLARE_CCTK_PARAMETERS
        char param_name[100];
        sprintf(param_name, "track_opposite[%d]", itarget);
        CCTK_ParameterSet(param_name, "TargetTracker", "no");
        // Update flags manually
        is_opposite[itarget] = 0;
        is_adjusted[itarget] = tracker_adjust[itarget];
        
    // Case 2: adjustment to opposite
    } else if (was_adjusted && track_opposite[itarget]) {
        
        // Set tracker_adjust parameter, will be effective at the next DECLARE_CCTK_PARAMETERS
        char param_name[100];
        sprintf(param_name, "tracker_adjust[%d]", itarget);
        CCTK_ParameterSet(param_name, "TargetTracker", "no");
        // Update flags manually
        is_adjusted[itarget] = 0;
        is_opposite[itarget] = track_opposite[itarget];
    // Case 3: no exclusion problem
    } else {
        is_opposite[itarget] = track_opposite[itarget];
        is_adjusted[itarget] = tracker_adjust[itarget];
    }

    // Set adjustment values if needed
    if (is_opposite[itarget] || is_adjusted[itarget]) {
        adj_fac_x[itarget] = is_opposite[itarget] ? -1 : tracker_x_adjust_factor[itarget];
        adj_fac_y[itarget] = is_opposite[itarget] ? -1 : tracker_y_adjust_factor[itarget];
        adj_fac_z[itarget] = is_opposite[itarget] ? -1 : tracker_z_adjust_factor[itarget];
        adj_ori_x[itarget] = is_opposite[itarget] ?  0 : tracker_x_adjust_origin[itarget];
        adj_ori_y[itarget] = is_opposite[itarget] ?  0 : tracker_y_adjust_origin[itarget];
        adj_ori_z[itarget] = is_opposite[itarget] ?  0 : tracker_z_adjust_origin[itarget];
    }

    // Info in case of changes
    if (verbose) {

        if (is_opposite[itarget] != was_opposite) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d is %s tracking the opposite of the target.", 
                cctk_iteration, cctk_time, itarget, is_opposite[itarget] ? "now" : "no longer");

            if (was_opposite && is_adjusted[itarget]) {
                CCTK_VINFO("This is due to dynamic activation of adjustment.");
            }
        }

        if (is_adjusted[itarget] != was_adjusted) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d adjustment was %sactivated.", 
                cctk_iteration, cctk_time, itarget, is_adjusted[itarget] ? "" : "de");

            if (was_adjusted && is_opposite[itarget]) {
                CCTK_VINFO("This is due to dynamic activation of tracking the opposite of the target.");
            }

            if (is_adjusted[itarget]) {
                CCTK_VINFO("Adjustment parameters for tracker %d: fac_x = %g, ori_x = %g; fac_y = %g, ori_y = %g; fac_z = %g, ori_z = %g.", 
                    itarget, adj_fac_x[itarget], adj_ori_x[itarget], adj_fac_y[itarget], adj_ori_y[itarget], adj_fac_z[itarget], adj_ori_z[itarget]);
            }
        }

    } // end if verbose

    return;
}

///////////////////////////////////////////////////////////////////////////////
// Helper function to update the is_com_computed flag.
///////////////////////////////////////////////////////////////////////////////

void UpdateIsComComputed(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // Value of the flag before possible update
    CCTK_INT was_com_computed = is_com_computed[itarget];

    // Update value of internal is_com_computed flag
    // based on compute_com parameter (which is STEERABLE=ALWAYS)
    is_com_computed[itarget] = compute_com[itarget];

    // Info in case of change
    if (verbose) {
        if (is_com_computed[itarget] != was_com_computed) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d center of mass computation was %sactivated.", 
                cctk_iteration, cctk_time, itarget, is_com_computed[itarget] ? "" : "de");
        }
    }

    return;
}

///////////////////////////////////////////////////////////////////////////////
// Helper function to update the is_active flag of the target,
// based on the current parameters and flags.
// Calls TargetActivationCondition to update the is_active flag.
///////////////////////////////////////////////////////////////////////////////
void UpdateActiveStatus(CCTK_ARGUMENTS, CCTK_INT itarget) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;
    

    // Value of the flag before possible update
    CCTK_INT was_active = is_active[itarget];

    // Check if the target is active now
    TargetActivationCondition(CCTK_PASS_CTOC, itarget);

    // Info in case of change
    if (verbose) {
        if (is_active[itarget] != was_active) {
            CCTK_VINFO("At iteration %d (simulation time %g), tracker %d was %sactivated.", 
                cctk_iteration, cctk_time, itarget, is_active[itarget] ? "" : "de");
        }
    }

    return;
}

///////////////////////////////////////////////////////////////////////////////
// Helper function to check a change of target for one dimension (x, y, z)
///////////////////////////////////////////////////////////////////////////////
void TargetChangeOneDim (CCTK_ARGUMENTS, struct TargetInfoBundleOneDim bundle) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    // Unpack bundle
    const CCTK_INT itarget    = bundle.itarget;
    CCTK_INT* ptr_current_id  = bundle.ptr_current_id;
    const char* tgt_name      = bundle.tgt_name;
    const char* dim_name      = bundle.dim_name;

    // "New" target
    const CCTK_INT tgt_id = CCTK_Equals(tgt_name, "") ? -1 : CCTK_VarIndex(tgt_name);
    if (tgt_id != *ptr_current_id) { // Target has changed
    
        // Check if target is fixed
        if (!CCTK_Equals(tgt_name, "")) {
            
            // Check if new target exists
            if (tgt_id < 0) { // No such variable
                char error_message [1000]; 
                sprintf(error_message, "Could not get index of target %d %s variable %s", itarget, dim_name, tgt_name);
                TerminateHelper(CCTK_PASS_CTOC, error_message, itarget);
                return;
            }
            
            // Check if new target is a grid scalar
            if (CCTK_GroupTypeFromVarI(tgt_id) != CCTK_SCALAR) {
                char error_message [1000];
                sprintf(error_message, "Target %d %s variable %s is not a grid scalar.", itarget, dim_name, tgt_name);
                TerminateHelper(CCTK_PASS_CTOC, error_message, itarget);
                return;
            }
        }
        
        // Target is valid: update target_id
        if (verbose) {
            // WARNING: CCTK_VarName returns NULL for invalid (e.g. negative) indices (see CCTK_VarName in the flesh)
            const char* from_name = (*ptr_current_id >= 0) ? CCTK_VarName(*ptr_current_id) : "(fixed)";
            CCTK_VINFO("At iteration %d (simulation time %g), target %d %s component was successfully changed from '%s' to '%s'", 
                cctk_iteration, cctk_time,
                itarget, dim_name,
                from_name,
                CCTK_Equals(tgt_name, "") ? "(fixed)" : tgt_name
            );
        }
        *ptr_current_id = tgt_id;
    }
}

////////////////////////////////////////////////////////////////////////////////
// Wrapper function to update flags based on current parameters,
// since they can have been steered. 
// Must be called before other functions of this thorn (or at least before
// up-to-date flags are needed).
// Groups together tracking and CoM updates, but those could be separated.
////////////////////////////////////////////////////////////////////////////////

void UpdateFlagsFromParameters(CCTK_ARGUMENTS) {
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    for (CCTK_INT itarget = 0; itarget < nmax_targets; itarget++) {

        // Check if update is needed
        if (!FlagsUpdateCondition(CCTK_PASS_CTOC, itarget)) {
            continue;
        }

        // ----- Call the individual update functions -----

        // Update value of internal is_tracked flag 
        // based on track parameter (which is STEERABLE=ALWAYS)
        UpdateIsTracked(CCTK_PASS_CTOC, itarget);

        // Update value of is_loc_from_surface flag 
        // based on loc_from_surface_mode parameter (which is STEERABLE=ALWAYS)
        UpdateIsLocFromSurface(CCTK_PASS_CTOC, itarget);

        // Update value of is_opposite and is_adjusted flags 
        // based on track_opposite and tracker_adjust parameters (which are STEERABLE=ALWAYS)
        UpdateAdjustment(CCTK_PASS_CTOC, itarget);

        // Update value of is_com_computed flag 
        // based on compute_com parameter (which is STEERABLE=ALWAYS)
        UpdateIsComComputed(CCTK_PASS_CTOC, itarget);

        // Update is_active flag based on the current parameters/flags
        // Make sure the relevant ones are up to date before calling this function
        UpdateActiveStatus(CCTK_PASS_CTOC, itarget);
        
        // ----- Check if target has changed and is valid -----
        if (is_active[itarget]) {
            struct TargetInfoBundleOneDim bundle_x = {itarget, &target_id_x[itarget], target_x[itarget], "x"};
            TargetChangeOneDim(CCTK_PASS_CTOC, bundle_x);
            struct TargetInfoBundleOneDim bundle_y = {itarget, &target_id_y[itarget], target_y[itarget], "y"};
            TargetChangeOneDim(CCTK_PASS_CTOC, bundle_y);
            struct TargetInfoBundleOneDim bundle_z = {itarget, &target_id_z[itarget], target_z[itarget], "z"};
            TargetChangeOneDim(CCTK_PASS_CTOC, bundle_z);
        }
    
    } // end for itarget
    return;
}

