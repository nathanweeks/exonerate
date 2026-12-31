/****************************************************************\
*                                                                *
*  Library for reading large and/or split files                  *
*                                                                *
*  Guy St.C. Slater..   mailto:guy@ebi.ac.uk                     *
*  Copyright (C) 2000-2009.  All Rights Reserved.                *
*                                                                *
*  This source code is distributed under the terms of the        *
*  GNU General Public License, version 3. See the file COPYING   *
*  or http://www.gnu.org/licenses/gpl.txt for details            *
*                                                                *
*  If you use this code, please keep this notice intact.         *
*                                                                *
\****************************************************************/

#include <stdio.h>
#include "compoundfile.h"

/* Read the range [start, stop) set with CompoundFile_set_limits(),
 * checking that CompoundFile_is_finished() is TRUE exactly when the
 * stop limit has been reached. Returns the number of errors.
 */
static gint check_limits(GPtrArray *path_list,
                         gint start_id, CompoundFile_Pos start,
                         gint stop_id, CompoundFile_Pos stop,
                         CompoundFile_Pos expect_length){
    register CompoundFile *cf = CompoundFile_create(path_list, FALSE);
    register CompoundFile_Location
        *cfl_start = CompoundFile_Location_create(cf, start, start_id),
        *cfl_stop = CompoundFile_Location_create(cf, stop, stop_id);
    register CompoundFile_Pos length = 0;
    register gint errors = 0;
    CompoundFile_set_limits(cf, cfl_start, cfl_stop);
    CompoundFile_Location_destroy(cfl_start);
    CompoundFile_Location_destroy(cfl_stop);
    while(TRUE){
        if(CompoundFile_is_finished(cf) != (length == expect_length))
            errors++;
        if(CompoundFile_getc(cf) == EOF)
            break;
        length++;
        }
    if(length != expect_length)
        errors++;
    if(errors)
        g_printerr("Error: %d wrong answers reading range"
                   " from file %d to file %d\n", errors, start_id, stop_id);
    CompoundFile_destroy(cf);
    return errors;
    }

int main(void){
    register gchar *path_a =
        g_strconcat(SOURCE_ROOT_DIR, G_DIR_SEPARATOR_S,
                    "src", G_DIR_SEPARATOR_S,
                    "general", G_DIR_SEPARATOR_S,
                    "compoundfile.h", NULL);
    register gchar *path_b =
        g_strconcat(SOURCE_ROOT_DIR, G_DIR_SEPARATOR_S,
                    "src", G_DIR_SEPARATOR_S,
                    "general", G_DIR_SEPARATOR_S,
                    "compoundfile.c", NULL);
    register gchar *path_c =
        g_strconcat(SOURCE_ROOT_DIR, G_DIR_SEPARATOR_S,
                    "src", G_DIR_SEPARATOR_S,
                    "general", G_DIR_SEPARATOR_S,
                    "compoundfile.test.c", NULL);
    register CompoundFile *cf;
    register gint ch, total = 0;
    register GPtrArray *path_list = g_ptr_array_new(), *rotated_list;
    register CompoundFile_Pos total_length;
    register CompoundFile_Location *cfl_start, *cfl_stop;
    register CompoundFile_Element *cfe;
    register gint i, j, k, errors = 0;
    CompoundFile_Pos stop[4] = {0, 5, COMPOUND_FILE_BUFFER_SIZE,
                                COMPOUND_FILE_BUFFER_SIZE+2};
    CompoundFile_Pos span_length;
    g_ptr_array_add(path_list, path_a);
    g_ptr_array_add(path_list, path_b);
    g_ptr_array_add(path_list, path_c);
    cf = CompoundFile_create(path_list, TRUE);
    g_message("Compound file:");
    while((ch = CompoundFile_getc(cf)) != EOF){
        g_print("%c", ch);
        total++;
        }
    g_message("--");
    g_message("Compound file again:");
    CompoundFile_rewind(cf);
    while((ch = CompoundFile_getc(cf)) != EOF)
        g_print("%c", ch);
    g_message("--");
    /* Read central half of compound file */
    total_length = CompoundFile_get_length(cf);
    cfl_start = CompoundFile_Location_from_pos(cf, total_length/4);
    cfl_stop = CompoundFile_Location_from_pos(cf, (total_length/4)*3);
    CompoundFile_set_limits(cf, cfl_start, cfl_stop);
    g_print("File truncated from [");
    CompoundFile_Pos_print(stdout, total_length);
    g_print("] to [");
    CompoundFile_Pos_print(stdout, CompoundFile_get_length(cf));
    g_print("]\n");
    CompoundFile_Location_destroy(cfl_start);
    CompoundFile_Location_destroy(cfl_stop);
    g_message("Middle half:");
    while((ch = CompoundFile_getc(cf)) != EOF)
        g_print("%c", ch);
    g_message("\n--");
    CompoundFile_destroy(cf);
    /* Check CompoundFile_is_finished() for ranges in each file, ending at
     * its start, a few bytes in, and (if the file is long enough) either
     * side of a buffer boundary, and for a range from the last byte of
     * the first file to a few bytes into the last file. Rotating the
     * list puts each file first, in the middle and last, so the longest
     * file, compoundfile.c, crosses a buffer boundary in each position.
     */
    for(k = 0; k < path_list->len; k++){
        rotated_list = g_ptr_array_new();
        for(i = 0; i < path_list->len; i++)
            g_ptr_array_add(rotated_list,
                            path_list->pdata[(i+k) % path_list->len]);
        cf = CompoundFile_create(rotated_list, FALSE);
        span_length = 1;
        for(i = 0; i < cf->element_list->len; i++){
            cfe = cf->element_list->pdata[i];
            for(j = 0; j < 4; j++)
                if(stop[j] < cfe->length)
                    errors += check_limits(rotated_list,
                                           i, 0, i, stop[j], stop[j]);
            if(i && (i+1 < cf->element_list->len))
                span_length += cfe->length;
            }
        cfe = cf->element_list->pdata[0];
        errors += check_limits(rotated_list, 0, cfe->length-1,
                               cf->element_list->len-1, 5, span_length+5);
        CompoundFile_destroy(cf);
        g_ptr_array_free(rotated_list, TRUE);
        }
    if(errors)
        g_printerr("CompoundFile_is_finished() check failed\n");
    else
        g_message("CompoundFile_is_finished() check passed");
    /**/
    g_ptr_array_free(path_list, TRUE);
    g_free(path_a);
    g_free(path_b);
    g_free(path_c);
    return errors ? 1 : 0;
    }

