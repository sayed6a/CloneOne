-- Read-only verification queries for the optional CloneOne comments database.
-- Run in the Supabase SQL editor after applying supabase_comments.sql.

select grantee, privilege_type
from information_schema.role_table_grants
where table_schema = 'public'
  and table_name = 'cloneone_comments'
  and grantee in ('anon', 'authenticated')
order by grantee, privilege_type;

select grantee, privilege_type, column_name
from information_schema.column_privileges
where table_schema = 'public'
  and table_name = 'cloneone_comments'
  and grantee in ('anon', 'authenticated')
order by grantee, privilege_type, column_name;

select policyname, roles, cmd, qual, with_check
from pg_policies
where schemaname = 'public'
  and tablename = 'cloneone_comments'
order by policyname;

select trigger_name, event_manipulation, action_timing
from information_schema.triggers
where event_object_schema = 'public'
  and event_object_table = 'cloneone_comments'
order by trigger_name;
