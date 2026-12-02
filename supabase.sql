-- Run this once in your Supabase project: SQL Editor -> New query -> paste -> Run.
-- It creates one table that holds each user's progress, and rules so that
-- every signed-in user can only read and change their own row.

create table if not exists public.progress (
  user_id    uuid primary key references auth.users(id) on delete cascade,
  data       jsonb not null default '{}'::jsonb,
  updated_at timestamptz not null default now(),
  constraint progress_size check (pg_column_size(data) < 500000)
);

alter table public.progress enable row level security;

create policy "read own progress" on public.progress
  for select to authenticated using ((select auth.uid()) = user_id);

create policy "insert own progress" on public.progress
  for insert to authenticated with check ((select auth.uid()) = user_id);

create policy "update own progress" on public.progress
  for update to authenticated
  using ((select auth.uid()) = user_id)
  with check ((select auth.uid()) = user_id);

create policy "delete own progress" on public.progress
  for delete to authenticated using ((select auth.uid()) = user_id);
